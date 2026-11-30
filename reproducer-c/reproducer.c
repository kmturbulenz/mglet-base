#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* Change these parameters to control memory use and work. */
enum {
    n_objects = 64,
    max_array_size = 128,
    n_iterations = 20
};
static const float real_tolerance = 32.0f * FLT_EPSILON;

_Static_assert(FLT_RADIX == 2 && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128,
    "This reproducer requires single-precision float");

typedef struct {
    int32_t *values;
    float *real_values;
} buffer_t;

/* C uses composition in place of Fortran type extension. */
typedef struct {
    buffer_t buffer;
    int n_values;
} object_t;

typedef struct {
    object_t *objects;
} collection_t;

static void check(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

/* Unlike Fortran, C must explicitly free every nested allocation. */
static void free_collection(collection_t *collection)
{
    for (int i = 0; i < n_objects; ++i) {
        free(collection->objects[i].buffer.values);
        free(collection->objects[i].buffer.real_values);
    }
    free(collection->objects);
    collection->objects = NULL;
}

int main(void)
{
    collection_t temporary = {NULL};
    collection_t result = {NULL};

    check(n_objects > 0, "n_objects must be positive");
    check(max_array_size > 0, "max_array_size must be positive");
    check(n_iterations >= 0, "n_iterations must be nonnegative");

    int64_t total_increment =
        (int64_t)n_iterations * ((int64_t)n_iterations + 1) / 2;
    check(total_increment + n_objects + (int64_t)max_array_size <= INT32_MAX,
        "Parameters would overflow integer values");
    int32_t increment = (int32_t)total_increment;

    printf("Objects: %d\n", n_objects);
    printf("Maximum inner array size: %d\n", max_array_size);
    printf("Iterations: %d\n", n_iterations);

    temporary.objects = malloc((size_t)n_objects * sizeof *temporary.objects);
    check(temporary.objects != NULL, "Temporary object allocation failed");

    for (int i = 0; i < n_objects; ++i) {
        object_t *object = &temporary.objects[i];
        object->n_values = 1 + i % max_array_size;
        object->buffer.values =
            malloc((size_t)max_array_size * sizeof *object->buffer.values);
        object->buffer.real_values =
            malloc((size_t)max_array_size * sizeof *object->buffer.real_values);
        check(object->buffer.values != NULL &&
            object->buffer.real_values != NULL,
            "Temporary values allocation failed");

        for (int j = 0; j < max_array_size; ++j) {
            object->buffer.values[j] = -1;
            object->buffer.real_values[j] = -1.0f;
        }
        for (int j = 0; j < object->n_values; ++j) {
            object->buffer.values[j] = (int32_t)(i + 1) + (int32_t)(j + 1);
            object->buffer.real_values[j] =
                (float)(i + 1) + 0.5f * (float)(j + 1);
        }
    }

    result.objects = malloc((size_t)n_objects * sizeof *result.objects);
    check(result.objects != NULL, "Result object allocation failed");

    for (int i = 0; i < n_objects; ++i) {
        object_t *object = &result.objects[i];
        const object_t *source = &temporary.objects[i];
        object->n_values = source->n_values;
        object->buffer.values =
            malloc((size_t)object->n_values * sizeof *object->buffer.values);
        object->buffer.real_values =
            malloc((size_t)object->n_values * sizeof *object->buffer.real_values);
        check(object->buffer.values != NULL &&
            object->buffer.real_values != NULL,
            "Result values allocation failed");

        for (int j = 0; j < object->n_values; ++j) {
            object->buffer.values[j] = source->buffer.values[j];
            object->buffer.real_values[j] = source->buffer.real_values[j];
        }
        for (int j = 0; j < object->n_values; ++j) {
            int32_t expected = (int32_t)(i + 1) + (int32_t)(j + 1);
            check(object->buffer.values[j] == expected, "Incorrect copied value");
            float real_expected = (float)(i + 1) + 0.5f * (float)(j + 1);
            check(fabsf(object->buffer.real_values[j] - real_expected) <=
                real_tolerance * fmaxf(1.0f, fabsf(real_expected)),
                "Incorrect copied real value");
        }
    }

    free_collection(&temporary);
    check(temporary.objects == NULL,
        "Temporary object array is still allocated");

    for (int iteration = 1; iteration <= n_iterations; ++iteration) {
        for (int i = 0; i < n_objects; ++i) {
            object_t *object = &result.objects[i];
            for (int j = 0; j < object->n_values; ++j) {
                object->buffer.values[j] += (int32_t)iteration;
                object->buffer.real_values[j] += 0.25f * (float)iteration;
            }
        }
    }

    for (int i = 0; i < n_objects; ++i) {
        object_t *object = &result.objects[i];
        for (int j = 0; j < object->n_values; ++j) {
            int32_t expected = (int32_t)(i + 1) + (int32_t)(j + 1) + increment;
            check(object->buffer.values[j] == expected,
                "Incorrect value after dummy operations");
            float real_expected = (float)(i + 1) + 0.5f * (float)(j + 1) +
                0.25f * (float)increment;
            check(fabsf(object->buffer.real_values[j] - real_expected) <=
                real_tolerance * fmaxf(1.0f, fabsf(real_expected)),
                "Incorrect real value after dummy operations");
        }
        free(object->buffer.values);
        object->buffer.values = NULL;
        free(object->buffer.real_values);
        object->buffer.real_values = NULL;
        check(object->buffer.values == NULL,
            "Result inner array is still allocated");
        check(object->buffer.real_values == NULL,
            "Result real inner array is still allocated");
    }

    free(result.objects);
    result.objects = NULL;
    check(result.objects == NULL, "Result object array is still allocated");
    puts("PASS: allocation, operations, checks and deallocation");
    return EXIT_SUCCESS;
}
