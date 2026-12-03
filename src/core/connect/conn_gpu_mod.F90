MODULE conn_gpu_mod

    USE MPI_f08
    USE precision_mod
    USE commbuf_mod, ONLY: sendbuf, recvbuf
    USE err_mod, ONLY: errr, errr_kernel
    USE grids_mod, ONLY: level, maxlevel, minlevel, get_mgdims
    USE comms_mod, ONLY: myid, numprocs
    USE field_mod
    USE connect_core_mod
    USE fieldpool_mod
    USE pointers_mod, ONLY: get_ip3
    USE profile_tools_mod

    ! Task-based communication for efficient execution on GPUs.
    !
    ! Overview
    !   - At init, all possible exchanges (every send / receive / self
    !     connection, for one and for two layers) are described once as
    !     index-range boxes with a bit mask (build_boxes). The tables stay
    !     resident on the device.
    !   - On every call, a request word (which fields, corners, direction,
    !     layers, levels) selects boxes from these tables. The only host work
    !     is one integer loop over the boxes that computes the buffer offsets
    !     and message lengths (build_variant).
    !   - Send and receive kernels run flat over the buffer index, the
    !     self-copy kernel runs flat over the cells of the selected boxes.

    IMPLICIT NONE (type, external)
    PRIVATE

    ! Bits of the box mask
    !   bits 0..5: field v1, v2, v3, s1, s2, s3 is carried when the call has
    !              normal=.TRUE. (without normal, every present field is
    !              carried by every box)
    INTEGER(int32), PARAMETER :: bit_edge = 6
    INTEGER(int32), PARAMETER :: bit_corner = 7
    INTEGER(int32), PARAMETER :: bit_even = 8      ! faces 2, 4, 6
    INTEGER(int32), PARAMETER :: bit_odd = 9       ! faces 1, 3, 5
    INTEGER(int32), PARAMETER :: bit_layer1 = 10   ! region for layers=1
    INTEGER(int32), PARAMETER :: bit_layer2 = 11   ! region for layers=2
    INTEGER(int32), PARAMETER :: allfields = 63

    ! One MPI message to or from a neighbour rank
    TYPE :: mpitask_t
        INTEGER(intk) :: iprocnbr
        INTEGER(intk) :: messagelength
        INTEGER(intk) :: counter
    END TYPE mpitask_t

    ! Region of a grid that is packed (send) or unpacked (receive)
    TYPE :: xbox_t
        INTEGER(intk) :: igrid
        INTEGER(intk) :: istart, istop, jstart, jstop, kstart, kstop
        INTEGER(intk) :: area
        INTEGER(intk) :: ilevel    ! level of the receiving grid
        INTEGER(intk) :: peer      ! rank of the communication partner
        INTEGER(int32) :: mask
    END TYPE xbox_t

    ! Direct copy between two grids of this rank
    TYPE :: selfbox_t
        INTEGER(intk) :: igrid, igrid_d
        INTEGER(intk) :: ip3, ip3_d
        INTEGER(intk) :: kk, jj, kk_d, jj_d
        ! Origin and extents of the destination region
        INTEGER(intk) :: istart_d, jstart_d, kstart_d
        INTEGER(intk) :: nj, nk
        ! Source index minus destination index
        INTEGER(intk) :: ioff, joff, koff
        INTEGER(intk) :: area
        INTEGER(intk) :: ilevel
        INTEGER(int32) :: mask
    END TYPE selfbox_t

    ! A box selected for the current call: its position in the message
    ! buffer and the fields it carries (bit f-1 set for field f)
    TYPE :: actbox_t
        INTEGER(intk) :: off
        INTEGER(intk) :: ibox
        INTEGER(int32) :: fm
    END TYPE actbox_t

    ! Static tables, built once in init_conn_gpu
    INTEGER(intk) :: nsendbox = 0, nrecvbox = 0, nselfbox = 0
    TYPE(xbox_t), ALLOCATABLE :: sendbox(:), recvbox(:)
    TYPE(selfbox_t), ALLOCATABLE :: selfbox(:)
    ! Cumulative number of cells of the self boxes, cumself(0) = 0
    INTEGER(intk), ALLOCATABLE :: cumself(:)
    ! First and last self box of a (level, layer), host only
    INTEGER(intk), ALLOCATABLE :: lvlfirst(:, :), lvllast(:, :)
    !$omp declare target(sendbox, recvbox, selfbox, cumself)

    ! The layout of the buffers for one request (variant): the boxes that
    ! take part, their positions in the buffers, the MPI messages and the
    ! range of self boxes. It depends on the request only, so it is built once
    ! and reused (get_variant). The active boxes of all variants are stored
    ! in one pool on the device, one column per variant.
    TYPE :: variant_t
        LOGICAL :: valid = .FALSE.
        LOGICAL :: pinned = .FALSE.
        INTEGER(int64) :: lastuse = 0
        INTEGER(intk) :: key(6) = 0
        INTEGER(intk) :: nsendact = 0, nrecvact = 0
        INTEGER(intk) :: nsendtotal = 0, nrecvtotal = 0
        INTEGER(intk) :: selffirst = 1, selflast = 0
        INTEGER(intk) :: nsendmsg = 0, nrecvmsg = 0
        TYPE(mpitask_t), ALLOCATABLE :: sendmsgs(:), recvmsgs(:)
    END TYPE variant_t

    ! Slots 1..npinned hold the requests that are built at init and kept for
    ! the whole run (pinned), the following ndynamic slots are filled on
    ! first use and reused least-recently-used first.
    INTEGER(intk), PARAMETER :: ndynamic = 32
    INTEGER(intk) :: npinned = 0, nslots = 0
    ! Counts the calls to order the variants by last use. It stays 64 bit:
    ! a 32 bit counter would overflow after about 2e9 calls.
    INTEGER(int64) :: usecount = 0
    TYPE(variant_t), ALLOCATABLE :: variants(:)
    TYPE(actbox_t), ALLOCATABLE :: sendact(:, :), recvact(:, :)
    !$omp declare target(sendact, recvact)

    ! Request arrays
    TYPE(MPI_Request), ALLOCATABLE :: sendreqs(:), recvreqs(:)
    TYPE(MPI_Status), ALLOCATABLE :: recvstatus(:)
    INTEGER(intk) :: nsend, nrecv

    ! Pointers to fields passed to conn_gpu, point to dummy field if not present
    TYPE(field_t), POINTER :: f1 => NULL(), f2 => NULL(), f3 => NULL(), &
        f4 => NULL(), f5 => NULL(), f6 => NULL()

    LOGICAL :: is_init = .FALSE.

    PUBLIC :: conn_gpu, init_conn_gpu, finish_conn_gpu
CONTAINS
    ! Task-based communication for efficient execution on GPUs.
    SUBROUTINE conn_gpu(ilevel, layers, v1, v2, v3, s1, s2, s3, corners, &
            normal, forward, ityp)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in), OPTIONAL :: ilevel, layers
        TYPE(field_t), OPTIONAL, TARGET, INTENT(inout) :: v1, v2, v3, s1, s2, s3
        LOGICAL, OPTIONAL, INTENT(in) :: corners, normal
        INTEGER(intk), OPTIONAL, INTENT(in) :: forward
        CHARACTER(len=1), OPTIONAL, INTENT(in) :: ityp

        ! Local variables
        TYPE(field_t), POINTER :: dummy
        INTEGER(intk) :: minconlvl, maxconlvl, nplane, fwd
        LOGICAL :: vertices, normal2
        INTEGER(int32) :: reqf, relax, excluded
        INTEGER(intk) :: islot

        IF (.NOT. is_init) CALL errr(__FILE__, __LINE__)

        IF (PRESENT(v1)) THEN
            IF (.NOT. (PRESENT(v2) .AND. PRESENT(v3))) THEN
                WRITE(*, *) "If one vector arg is present, all three " &
                    // "must be present."
                CALL errr(__FILE__, __LINE__)
            END IF
        ELSE IF (PRESENT(v2) .OR. PRESENT(v3)) THEN
            WRITE(*, *) "If one vector arg is present, all three " &
                // "must be present."
            CALL errr(__FILE__, __LINE__)
        END IF

        CALL push_field(dummy, "CONN_GPU_DUMMY")

        f1 => dummy
        f2 => dummy
        f3 => dummy
        f4 => dummy
        f5 => dummy
        f6 => dummy

        IF (PRESENT(ilevel)) THEN
            IF (ilevel < minlevel .OR. ilevel > maxlevel) THEN
                CALL errr(__FILE__, __LINE__)
            END IF
            minconlvl = ilevel
            maxconlvl = ilevel
        ELSE
            minconlvl = minlevel
            maxconlvl = maxlevel
        END IF

        nplane = 1
        IF (PRESENT(layers)) THEN
            nplane = layers
        END IF
        IF (nplane < 1 .OR. nplane > 2) THEN
            CALL errr(__FILE__, __LINE__)
        END IF

        vertices = .FALSE.
        IF (PRESENT(corners)) THEN
            vertices = corners
        END IF

        ! As in connect2, corners forbid explicit forward and normal arguments.
        fwd = 0
        IF (PRESENT(forward)) THEN
            IF (vertices) THEN
                CALL errr(__FILE__, __LINE__)
            END IF
            IF (forward > 0) THEN
                fwd = 1
            ELSE IF (forward < 0) THEN
                fwd = -1
            END IF
        END IF

        IF (PRESENT(ityp)) THEN
            WRITE(*, *) "ITYP is not supported by conn_gpu."
            CALL errr(__FILE__, __LINE__)
        END IF

        ! Fields that are part of the request, bit f-1 for field f
        reqf = 0
        IF (PRESENT(v1)) THEN
            f1 => v1
            reqf = IBSET(reqf, 0)
        END IF
        IF (PRESENT(v2)) THEN
            f2 => v2
            reqf = IBSET(reqf, 1)
        END IF
        IF (PRESENT(v3)) THEN
            f3 => v3
            reqf = IBSET(reqf, 2)
        END IF
        IF (PRESENT(s1)) THEN
            f4 => s1
            reqf = IBSET(reqf, 3)
        END IF
        IF (PRESENT(s2)) THEN
            f5 => s2
            reqf = IBSET(reqf, 4)
        END IF
        IF (PRESENT(s3)) THEN
            f6 => s3
            reqf = IBSET(reqf, 5)
        END IF
        IF (reqf == 0) THEN
            CALL errr(__FILE__, __LINE__)
        END IF

        normal2 = .FALSE.
        IF (PRESENT(normal)) THEN
            IF (vertices) THEN
                CALL errr(__FILE__, __LINE__)
            END IF
            normal2 = normal
        END IF
        IF (normal2) THEN
            IF (.NOT. PRESENT(v1)) THEN
                WRITE(*, *) "normal=.TRUE. require a vector v1, v2, v3."
                CALL errr(__FILE__, __LINE__)
            END IF
        END IF

        CALL make_request(vertices, normal2, fwd, nplane, excluded, relax)

        CALL get_variant(minconlvl, maxconlvl, nplane, excluded, relax, reqf, &
            islot)
        CALL execute_variant(islot, excluded, relax, reqf)

        f1 => NULL()
        f2 => NULL()
        f3 => NULL()
        f4 => NULL()
        f5 => NULL()
        f6 => NULL()

        CALL pop_field(dummy)
    END SUBROUTINE conn_gpu


    ! Translates the options of a call into the two words that select boxes
    ! and fields: "excluded" are the bits of the box mask that must not be
    ! set, "relax" is OR-ed to the mask before the fields are selected.
    PURE SUBROUTINE make_request(vertices, normal2, fwd, nplane, excluded, &
            relax)
        ! Subroutine arguments
        LOGICAL, INTENT(in) :: vertices, normal2
        INTEGER(intk), INTENT(in) :: fwd, nplane
        INTEGER(int32), INTENT(out) :: excluded, relax

        ! Without normal, every present field is carried by every box
        relax = allfields
        IF (normal2) relax = 0

        ! Bits of the box mask that must not be set for a box to take part
        excluded = 0
        IF (.NOT. vertices) THEN
            excluded = IBSET(excluded, bit_edge)
            excluded = IBSET(excluded, bit_corner)
        END IF
        IF (fwd == 1) excluded = IBSET(excluded, bit_even)
        IF (fwd == -1) excluded = IBSET(excluded, bit_odd)
        IF (nplane == 1) THEN
            excluded = IBSET(excluded, bit_layer2)
        ELSE
            excluded = IBSET(excluded, bit_layer1)
        END IF
    END SUBROUTINE make_request


    ! Key of a request: everything that decides which boxes and fields take
    ! part in a call
    PURE FUNCTION request_key(minconlvl, maxconlvl, nplane, excluded, relax, &
            reqf) RESULT(key)
        INTEGER(intk), INTENT(in) :: minconlvl, maxconlvl, nplane
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf
        INTEGER(intk) :: key(6)

        key = [minconlvl, maxconlvl, nplane, INT(excluded, intk), &
            INT(relax, intk), INT(reqf, intk)]
    END FUNCTION request_key


    ! Returns the slot that holds the layout for a request. A layout that is
    ! cached is reused, otherwise it is built into a free dynamic slot or
    ! into the least recently used one. Pinned slots are never reused.
    SUBROUTINE get_variant(minconlvl, maxconlvl, nplane, excluded, relax, &
            reqf, slot)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: minconlvl, maxconlvl, nplane
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf
        INTEGER(intk), INTENT(out) :: slot

        ! Local variables
        INTEGER(intk) :: key(6)
        INTEGER(intk) :: i

        key = request_key(minconlvl, maxconlvl, nplane, excluded, relax, reqf)
        usecount = usecount + 1

        DO i = 1, nslots
            IF (variants(i)%valid) THEN
                IF (ALL(variants(i)%key == key)) THEN
                    variants(i)%lastuse = usecount
                    slot = i
                    RETURN
                END IF
            END IF
        END DO

        ! Not cached: take a free dynamic slot or the least recently used
        slot = 0
        DO i = npinned + 1, nslots
            IF (.NOT. variants(i)%valid) THEN
                slot = i
                EXIT
            END IF
        END DO
        IF (slot == 0) THEN
            slot = npinned + 1
            DO i = npinned + 2, nslots
                IF (variants(i)%lastuse < variants(slot)%lastuse) slot = i
            END DO
        END IF

        CALL build_variant(slot, minconlvl, maxconlvl, nplane, excluded, &
            relax, reqf)
        variants(slot)%key = key
        variants(slot)%lastuse = usecount
        variants(slot)%valid = .TRUE.
    END SUBROUTINE get_variant


    ! Builds the layout of a request into the next pinned slot
    SUBROUTINE pin_variant(ipin, minconlvl, maxconlvl, nplane, vertices, &
            normal2, fwd, reqf)
        ! Subroutine arguments
        INTEGER(intk), INTENT(inout) :: ipin
        INTEGER(intk), INTENT(in) :: minconlvl, maxconlvl, nplane, fwd
        LOGICAL, INTENT(in) :: vertices, normal2
        INTEGER(int32), INTENT(in) :: reqf

        ! Local variables
        INTEGER(int32) :: excluded, relax

        ipin = ipin + 1
        IF (ipin > npinned) CALL errr(__FILE__, __LINE__)

        CALL make_request(vertices, normal2, fwd, nplane, excluded, relax)
        CALL build_variant(ipin, minconlvl, maxconlvl, nplane, excluded, &
            relax, reqf)
        variants(ipin)%key = request_key(minconlvl, maxconlvl, nplane, &
            excluded, relax, reqf)
        variants(ipin)%pinned = .TRUE.
        variants(ipin)%valid = .TRUE.
    END SUBROUTINE pin_variant


    ! Pins the layouts of the requests that the pressure solver makes, so
    ! that they are never rebuilt or evicted. A request that is missing here
    ! only costs the build on its first use. Keep npinned (init_conn_gpu) in
    ! sync with the number of requests below.
    SUBROUTINE prebuild_variants()
        ! Subroutine arguments
        ! none...

        ! Local variables
        INTEGER(intk) :: ilvl, ipin
        INTEGER(int32) :: reqf_s, reqf_vs

        reqf_s = IBSET(0_int32, 3)         ! s1
        reqf_vs = IOR(7_int32, reqf_s)     ! v1, v2, v3 and s1

        ipin = 0
        DO ilvl = minlevel, maxlevel
            ! Inner iterations: conn(ilevel, 1, s1=...), also with forward=-1
            CALL pin_variant(ipin, ilvl, ilvl, 1_intk, .FALSE., .FALSE., &
                0_intk, reqf_s)
            CALL pin_variant(ipin, ilvl, ilvl, 1_intk, .FALSE., .FALSE., &
                -1_intk, reqf_s)

            ! conn(ilevel, 2, v1=u, v2=v, v3=w, s1=p, corners=.TRUE.)
            CALL pin_variant(ipin, ilvl, ilvl, 2_intk, .TRUE., .FALSE., &
                0_intk, reqf_vs)
        END DO

        ! Outer iterations: conn(layers=1, s1=...)
        CALL pin_variant(ipin, minlevel, maxlevel, 1_intk, .FALSE., .FALSE., &
            0_intk, reqf_s)

        IF (ipin /= npinned) CALL errr(__FILE__, __LINE__)
    END SUBROUTINE prebuild_variants


    ! Selects the boxes of a request, computes where each of them goes in the
    ! message buffers and sets up the MPI messages, and copies the boxes to
    ! the device. Host only, no MPI calls.
    SUBROUTINE build_variant(slot, minconlvl, maxconlvl, nplane, excluded, &
            relax, reqf)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: slot
        INTEGER(intk), INTENT(in) :: minconlvl, maxconlvl, nplane
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf

        ! Local variables
        INTEGER(intk) :: ifirst, ilast, nsa, nra

        CALL profile_range_push("build_variant")

        CALL layout_boxes(nsendbox, sendbox, excluded, relax, reqf, &
            minconlvl, maxconlvl, buffer_limit(SIZE(sendbuf, kind=int64)), &
            variants(slot)%nsendact, sendact(:, slot), &
            variants(slot)%nsendmsg, variants(slot)%sendmsgs, &
            variants(slot)%nsendtotal)
        CALL layout_boxes(nrecvbox, recvbox, excluded, relax, reqf, &
            minconlvl, maxconlvl, buffer_limit(SIZE(recvbuf, kind=int64)), &
            variants(slot)%nrecvact, recvact(:, slot), &
            variants(slot)%nrecvmsg, variants(slot)%recvmsgs, &
            variants(slot)%nrecvtotal)

        ! Self boxes are sorted by layer and level, so the boxes of this
        ! request are one contiguous range of cells
        ifirst = lvlfirst(minconlvl, nplane)
        ilast = lvllast(maxconlvl, nplane)
        variants(slot)%selffirst = cumself(ifirst-1) + 1
        variants(slot)%selflast = cumself(ilast)

        ! Copy the boxes for the send and receive kernels to the device
        nsa = variants(slot)%nsendact
        nra = variants(slot)%nrecvact
        IF (nsa > 0) THEN
            !$omp target update to(sendact(1:nsa, slot))
        END IF
        IF (nra > 0) THEN
            !$omp target update to(recvact(1:nra, slot))
        END IF

        CALL profile_range_pop()
    END SUBROUTINE build_variant


    ! Number of values of a buffer, limited to what an intk can count. This is
    ! the one place where a 64 bit size is converted, the buffers are sized
    ! with 64 bit integers in commbuf_mod.
    PURE FUNCTION buffer_limit(n) RESULT(lim)
        INTEGER(int64), INTENT(in) :: n
        INTEGER(intk) :: lim

        lim = INT(MIN(n, INT(HUGE(lim), int64)), intk)
    END FUNCTION buffer_limit


    ! Loops over all boxes in their fixed order and lists those that take
    ! part in this call. A box carries POPCNT(fm) fields, each one in a
    ! contiguous block of "area" values. The blocks of all boxes of a peer
    ! form one message and the messages of all peers follow each other in the
    ! buffer, so "off" is a running offset over the whole buffer.
    SUBROUTINE layout_boxes(nbox, boxes, excluded, relax, reqf, minconlvl, &
            maxconlvl, bufsize, nact, act, nmsg, msgs, ntotal)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nbox
        TYPE(xbox_t), INTENT(in) :: boxes(:)
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf
        INTEGER(intk), INTENT(in) :: minconlvl, maxconlvl
        INTEGER(intk), INTENT(in) :: bufsize
        INTEGER(intk), INTENT(out) :: nact
        TYPE(actbox_t), INTENT(inout) :: act(:)
        INTEGER(intk), INTENT(out) :: nmsg
        TYPE(mpitask_t), INTENT(inout) :: msgs(:)
        INTEGER(intk), INTENT(out) :: ntotal

        ! Local variables
        INTEGER(intk) :: ibox, nf, counter, msglen
        INTEGER(int32) :: fm
        LOGICAL :: endofpeer

        nact = 0
        nmsg = 0
        counter = 0
        msglen = 0

        DO ibox = 1, nbox
            fm = 0
            IF (boxes(ibox)%ilevel >= minconlvl &
                    .AND. boxes(ibox)%ilevel <= maxconlvl) THEN
                fm = box_fields(boxes(ibox)%mask, excluded, relax, reqf)
            END IF

            IF (fm /= 0) THEN
                nact = nact + 1
                act(nact)%ibox = ibox
                act(nact)%off = counter + msglen
                act(nact)%fm = fm

                ! Check that the buffer does not overflow (before adding, so
                ! that the sum itself cannot overflow)
                nf = POPCNT(fm)
                IF (boxes(ibox)%area > 0) THEN
                    IF (nf > (bufsize - counter - msglen) &
                            / boxes(ibox)%area) THEN
                        CALL errr(__FILE__, __LINE__)
                    END IF
                END IF
                msglen = msglen + nf*boxes(ibox)%area
            END IF

            ! A message ends with the last box of a peer
            IF (msglen > 0) THEN
                IF (ibox == nbox) THEN
                    endofpeer = .TRUE.
                ELSE
                    endofpeer = (boxes(ibox+1)%peer /= boxes(ibox)%peer)
                END IF

                IF (endofpeer) THEN
                    nmsg = nmsg + 1
                    msgs(nmsg)%iprocnbr = boxes(ibox)%peer
                    msgs(nmsg)%messagelength = msglen
                    msgs(nmsg)%counter = counter
                    counter = counter + msglen
                    msglen = 0
                END IF
            END IF
        END DO

        ntotal = counter
    END SUBROUTINE layout_boxes


    ! Decides whether a box takes part in a call and which fields it carries.
    ! Used on host and device. The result has bit f-1 set for each field f
    ! that the box carries, and is zero if the box does not take part.
    PURE FUNCTION box_fields(mask, excluded, relax, reqf) RESULT(fm)
        !$omp declare target
        INTEGER(int32), INTENT(in) :: mask, excluded, relax, reqf
        INTEGER(int32) :: fm

        IF (IAND(mask, excluded) /= 0) THEN
            fm = 0
        ELSE
            fm = IAND(IAND(IOR(mask, relax), reqf), allfields)
        END IF
    END FUNCTION box_fields


    ! The k-th (counting from zero) set bit of fm among the bits 0..5, as
    ! field number 1..6. Returns 0 if there is no such bit.
    PURE FUNCTION nth_set_bit(fm, k) RESULT(f)
        !$omp declare target
        INTEGER(int32), INTENT(in) :: fm
        INTEGER(intk), INTENT(in) :: k
        INTEGER(int32) :: f

        INTEGER(int32) :: i
        INTEGER(intk) :: cnt

        f = 0
        cnt = 0
        DO i = 1, 6
            IF (BTEST(fm, i-1)) THEN
                IF (cnt == k) THEN
                    f = i
                    EXIT
                END IF
                cnt = cnt + 1
            END IF
        END DO
    END FUNCTION nth_set_bit


    ! Index of the box in the active list that contains buffer position t
    ! (zero based): the last entry with off <= t
    FUNCTION find_act(nact, act, t) RESULT(ia)
        !$omp declare target
        INTEGER(intk), INTENT(in) :: nact
        TYPE(actbox_t), INTENT(in) :: act(nact)
        INTEGER(intk), INTENT(in) :: t
        INTEGER(intk) :: ia

        INTEGER(intk) :: lo, hi, mid

        lo = 1
        hi = nact
        DO WHILE (lo < hi)
            mid = (lo + hi + 1) / 2
            IF (act(mid)%off <= t) THEN
                lo = mid
            ELSE
                hi = mid - 1
            END IF
        END DO
        ia = lo
    END FUNCTION find_act


    ! Index of the self box that contains cell number t (one based): the
    ! first box with cum(ib) >= t
    FUNCTION find_box(nbox, cum, t) RESULT(ib)
        !$omp declare target
        INTEGER(intk), INTENT(in) :: nbox
        INTEGER(intk), INTENT(in) :: cum(0:nbox)
        INTEGER(intk), INTENT(in) :: t
        INTEGER(intk) :: ib

        INTEGER(intk) :: lo, hi, mid

        lo = 1
        hi = nbox
        DO WHILE (lo < hi)
            mid = (lo + hi) / 2
            IF (cum(mid) >= t) THEN
                hi = mid
            ELSE
                lo = mid + 1
            END IF
        END DO
        ib = lo
    END FUNCTION find_box


    ! Value of field f (1..6) at position idx
    FUNCTION pick_field(f, idx, a1, a2, a3, a4, a5, a6) RESULT(val)
        !$omp declare target
        INTEGER(int32), INTENT(in) :: f
        INTEGER(intk), INTENT(in) :: idx
        REAL(realk), INTENT(in) :: a1(*), a2(*), a3(*), a4(*), a5(*), a6(*)
        REAL(realk) :: val

        val = 0.0_realk
        SELECT CASE (f)
        CASE (1)
            val = a1(idx)
        CASE (2)
            val = a2(idx)
        CASE (3)
            val = a3(idx)
        CASE (4)
            val = a4(idx)
        CASE (5)
            val = a5(idx)
        CASE (6)
            val = a6(idx)
        CASE DEFAULT
            CALL errr_kernel(__FILE__, __LINE__)
        END SELECT
    END FUNCTION pick_field


    ! Sets field f (1..6) at position idx
    SUBROUTINE put_field(f, idx, val, a1, a2, a3, a4, a5, a6)
        !$omp declare target
        INTEGER(int32), INTENT(in) :: f
        INTEGER(intk), INTENT(in) :: idx
        REAL(realk), INTENT(in) :: val
        REAL(realk), INTENT(inout) :: a1(*), a2(*), a3(*), a4(*), a5(*), a6(*)

        SELECT CASE (f)
        CASE (1)
            a1(idx) = val
        CASE (2)
            a2(idx) = val
        CASE (3)
            a3(idx) = val
        CASE (4)
            a4(idx) = val
        CASE (5)
            a5(idx) = val
        CASE (6)
            a6(idx) = val
        CASE DEFAULT
            CALL errr_kernel(__FILE__, __LINE__)
        END SELECT
    END SUBROUTINE put_field


    ! Executes the exchange of a request: receives are posted first, then
    ! the send buffers are packed and sent, the self copies are done while
    ! the messages are on their way, and finally the received data is
    ! unpacked.
    SUBROUTINE execute_variant(slot, excluded, relax, reqf)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: slot
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf

        ! Local variables
        INTEGER(intk) :: i
        INTEGER(int32) :: recvmessagelen

        CALL process_mpirecv(variants(slot)%nrecvmsg, variants(slot)%recvmsgs)

        CALL process_sendtasks(slot)
        CALL process_mpisend(variants(slot)%nsendmsg, variants(slot)%sendmsgs)
        CALL process_selftasks(slot, excluded, relax, reqf)

        CALL MPI_Waitall(nrecv, recvreqs, recvstatus)

        ! Security check -- not possible before message arrival
        DO i = 1, nrecv
            CALL MPI_Get_count(recvstatus(i), mglet_mpi_real, recvmessagelen)
            IF (recvmessagelen /= variants(slot)%recvmsgs(i)%messagelength) THEN
                CALL errr(__FILE__, __LINE__)
            END IF
        END DO

        CALL process_recvtasks(slot)
        CALL MPI_Waitall(nsend, sendreqs, MPI_STATUSES_IGNORE)
    END SUBROUTINE execute_variant


    SUBROUTINE init_conn_gpu()
        ! Subroutine arguments
        ! none...

        ! Local variables
        INTEGER(intk) :: nselfsend, nselfrecv, i

        IF (is_init) CALL errr(__FILE__, __LINE__)

        ! The maximum number of concurrent communications are the number
        ! of processes
        ALLOCATE(sendreqs(numprocs))
        ALLOCATE(recvreqs(numprocs))
        ALLOCATE(recvstatus(numprocs))
        nrecv = 0
        nsend = 0

        ! Slots for the layouts of requests. Pinned: three kinds of request
        ! of the pressure solver per level (see prebuild_variants) plus the
        ! outer iteration. MPI messages are only used on the host and do not
        ! exceed isend/irecv.
        npinned = 3 * (maxlevel - minlevel + 1) + 1
        nslots = npinned + ndynamic
        usecount = 0
        ALLOCATE(variants(nslots))
        DO i = 1, nslots
            ALLOCATE(variants(i)%sendmsgs(isend+1))
            ALLOCATE(variants(i)%recvmsgs(irecv+1))
        END DO

        ! The numbers of self sends and self receives must match
        CALL count_selftasks(nselfsend, nselfrecv)

        ! Describe all possible exchanges once
        CALL build_boxes(nselfsend)

        ! Space for the active boxes of every slot. Every box can be active
        ALLOCATE(sendact(MAX(nsendbox, 1), nslots))
        ALLOCATE(recvact(MAX(nrecvbox, 1), nslots))
        sendact(:, :)%ibox = 0
        sendact(:, :)%off = 0
        sendact(:, :)%fm = 0
        recvact(:, :)%ibox = 0
        recvact(:, :)%off = 0
        recvact(:, :)%fm = 0

        !$omp target enter data map(always, to: sendbox, recvbox, selfbox, &
        !$omp&  cumself, sendact, recvact)

        is_init = .TRUE.

        ! Build the layouts that are kept for the whole run
        CALL prebuild_variants()
    END SUBROUTINE init_conn_gpu


    SUBROUTINE count_selftasks(nselfsend, nselfrecv)
        ! Subroutine arguments
        INTEGER(intk), INTENT(out) :: nselfsend, nselfrecv

        ! Local variables
        INTEGER(intk) :: i, iprocnbr

        nselfsend = 0
        DO i = 1, isend
            iprocnbr = sendconns(1, i)
            IF (iprocnbr == myid) THEN
                nselfsend = nselfsend + 1
            END IF
        END DO

        nselfrecv = 0
        DO i = 1, irecv
            iprocnbr = recvconns(2, i)
            IF (iprocnbr == myid) THEN
                nselfrecv = nselfrecv + 1
            END IF
        END DO

        IF (nselfsend /= nselfrecv) THEN
            CALL errr(__FILE__, __LINE__)
        END IF
    END SUBROUTINE count_selftasks


    SUBROUTINE finish_conn_gpu()
        ! Subroutine arguments
        ! none...

        ! Local variables
        ! none...

        IF (.NOT. is_init) CALL errr(__FILE__, __LINE__)

        !$omp target exit data map(delete: sendbox, recvbox, selfbox, &
        !$omp&  cumself, sendact, recvact)

        DEALLOCATE(sendact)
        DEALLOCATE(recvact)
        DEALLOCATE(sendbox)
        DEALLOCATE(recvbox)
        DEALLOCATE(selfbox)
        DEALLOCATE(cumself)
        DEALLOCATE(lvlfirst)
        DEALLOCATE(lvllast)

        DEALLOCATE(variants)
        DEALLOCATE(sendreqs)
        DEALLOCATE(recvreqs)
        DEALLOCATE(recvstatus)

        nsendbox = 0
        nrecvbox = 0
        nselfbox = 0
        npinned = 0
        nslots = 0

        is_init = .FALSE.
    END SUBROUTINE finish_conn_gpu


    ! Describes all possible exchanges as boxes: one box per connection and
    ! per number of layers (1 and 2). The order of the send and receive boxes
    ! follows sendconns and recvconns, which keeps all boxes of a peer
    ! together and in the same order on both sides of a connection. The self
    ! boxes are sorted by layer, level and kind (face, edge, corner).
    SUBROUTINE build_boxes(nselfconn)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nselfconn

        ! Local variables
        INTEGER(intk) :: i, nplane, isb, irb, ntmp, ilayer, ilvl, icls, ib
        INTEGER(intk) :: pos
        TYPE(selfbox_t), ALLOCATABLE :: tmp(:)
        INTEGER(intk), ALLOCATABLE :: tlayer(:), tclass(:)

        ! Count the boxes
        nsendbox = 0
        DO i = 1, SIZE(sendconns, 2)
            IF (sendconns(1, i) /= myid) nsendbox = nsendbox + 2
        END DO

        nrecvbox = 0
        DO i = 1, SIZE(recvconns, 2)
            IF (recvconns(2, i) /= myid) nrecvbox = nrecvbox + 2
        END DO

        nselfbox = 2 * nselfconn

        ALLOCATE(sendbox(MAX(nsendbox, 1)))
        ALLOCATE(recvbox(MAX(nrecvbox, 1)))
        ALLOCATE(selfbox(MAX(nselfbox, 1)))
        ALLOCATE(cumself(0:MAX(nselfbox, 1)), source=0_intk)
        ALLOCATE(lvlfirst(minlevel:maxlevel, 2), source=1_intk)
        ALLOCATE(lvllast(minlevel:maxlevel, 2), source=0_intk)

        ALLOCATE(tmp(MAX(nselfbox, 1)))
        ALLOCATE(tlayer(MAX(nselfbox, 1)))
        ALLOCATE(tclass(MAX(nselfbox, 1)))

        ! Send boxes and self boxes (in connection order)
        isb = 0
        ntmp = 0
        DO i = 1, SIZE(sendconns, 2)
            DO nplane = 1, 2
                IF (sendconns(1, i) == myid) THEN
                    ntmp = ntmp + 1
                    IF (ntmp > nselfbox) CALL errr(__FILE__, __LINE__)
                    CALL make_selfbox(i, nplane, tmp(ntmp))
                    tlayer(ntmp) = nplane
                    tclass(ntmp) = face_class(sendconns(5, i))
                ELSE
                    isb = isb + 1
                    CALL make_sendbox(i, nplane, sendbox(isb))
                END IF
            END DO
        END DO
        IF (isb /= nsendbox .OR. ntmp /= nselfbox) THEN
            CALL errr(__FILE__, __LINE__)
        END IF

        ! Receive boxes (in connection order)
        irb = 0
        DO i = 1, SIZE(recvconns, 2)
            IF (recvconns(2, i) == myid) CYCLE
            DO nplane = 1, 2
                irb = irb + 1
                CALL make_recvbox(i, nplane, recvbox(irb))
            END DO
        END DO
        IF (irb /= nrecvbox) CALL errr(__FILE__, __LINE__)

        ! Sort the self boxes by layer, level and kind
        pos = 0
        DO ilayer = 1, 2
            DO ilvl = minlevel, maxlevel
                lvlfirst(ilvl, ilayer) = pos + 1
                DO icls = 1, 3
                    DO ib = 1, nselfbox
                        IF (tlayer(ib) == ilayer .AND. tclass(ib) == icls &
                                .AND. tmp(ib)%ilevel == ilvl) THEN
                            pos = pos + 1
                            selfbox(pos) = tmp(ib)
                            IF (tmp(ib)%area &
                                    > HUGE(0_intk) - cumself(pos-1)) THEN
                                CALL errr(__FILE__, __LINE__)
                            END IF
                            cumself(pos) = cumself(pos-1) + tmp(ib)%area
                        END IF
                    END DO
                END DO
                lvllast(ilvl, ilayer) = pos
            END DO
        END DO
        IF (pos /= nselfbox) CALL errr(__FILE__, __LINE__)

        DEALLOCATE(tmp)
        DEALLOCATE(tlayer)
        DEALLOCATE(tclass)
    END SUBROUTINE build_boxes


    ! Kind of a face number: 1 = face, 2 = edge, 3 = corner
    PURE FUNCTION face_class(iface) RESULT(icls)
        INTEGER(intk), INTENT(in) :: iface
        INTEGER(intk) :: icls

        IF (iface <= 6) THEN
            icls = 1
        ELSE IF (iface <= 18) THEN
            icls = 2
        ELSE
            icls = 3
        END IF
    END FUNCTION face_class


    ! Mask of a box, derived from the face of the receiving grid. Everything
    ! that decide() and the exU/exV/exW/exp1 rules test is a property of the
    ! connection and ends up in this mask.
    PURE FUNCTION box_mask(ifacerecv, nplane) RESULT(mask)
        INTEGER(intk), INTENT(in) :: ifacerecv, nplane
        INTEGER(int32) :: mask

        mask = 0

        ! Scalars are carried by all faces
        mask = IBSET(mask, 3)
        mask = IBSET(mask, 4)
        mask = IBSET(mask, 5)

        ! The velocity component normal to the face (used with normal=.TRUE.)
        IF (ifacerecv <= 2) THEN
            mask = IBSET(mask, 0)
        ELSE IF (ifacerecv <= 4) THEN
            mask = IBSET(mask, 1)
        ELSE IF (ifacerecv <= 6) THEN
            mask = IBSET(mask, 2)
        ELSE
            ! normal is never combined with corners
            mask = IOR(mask, 7_int32)
        END IF

        IF (ifacerecv <= 6) THEN
            IF (MOD(ifacerecv, 2_intk) == 0) THEN
                mask = IBSET(mask, bit_even)
            ELSE
                mask = IBSET(mask, bit_odd)
            END IF
        ELSE IF (ifacerecv <= 18) THEN
            mask = IBSET(mask, bit_edge)
        ELSE
            mask = IBSET(mask, bit_corner)
        END IF

        IF (nplane == 1) THEN
            mask = IBSET(mask, bit_layer1)
        ELSE
            mask = IBSET(mask, bit_layer2)
        END IF
    END FUNCTION box_mask


    ! Region of the sending grid that is packed for a connection of sendconns
    SUBROUTINE make_sendbox(isendconn, nplane, box)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: isendconn, nplane
        TYPE(xbox_t), INTENT(out) :: box

        ! Local variables
        INTEGER(intk) :: igrid, igrid_d, ifacerecv, ifacesend
        INTEGER(intk) :: istart, istop, jstart, jstop, kstart, kstop

        igrid_d = sendconns(3, isendconn)
        igrid = sendconns(4, isendconn)
        ifacerecv = sendconns(5, isendconn)
        ifacesend = sendconns(6, isendconn)

        CALL start_and_stop(igrid, facenbr(ifacerecv), istart, istop, &
            jstart, jstop, kstart, kstop, nplane, " ", nghost=1)
        CALL corr_start_stop(igrid, ifacesend, ifacerecv, &
            istart, istop, jstart, jstop, kstart, kstop, nplane, " ")

        box%igrid = igrid
        box%istart = istart
        box%istop = istop
        box%jstart = jstart
        box%jstop = jstop
        box%kstart = kstart
        box%kstop = kstop
        box%area = (istop-istart+1)*(jstop-jstart+1)*(kstop-kstart+1)
        box%ilevel = level(igrid_d)
        box%peer = sendconns(1, isendconn)
        box%mask = box_mask(ifacerecv, nplane)

        ! The message must have the size that the receiver expects
        IF (box%area /= face_area(igrid_d, ifacerecv, nplane, " ")) THEN
            CALL errr(__FILE__, __LINE__)
        END IF
    END SUBROUTINE make_sendbox


    ! Region of the receiving grid that is unpacked for a connection of
    ! recvconns
    SUBROUTINE make_recvbox(irecvconn, nplane, box)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: irecvconn, nplane
        TYPE(xbox_t), INTENT(out) :: box

        ! Local variables
        INTEGER(intk) :: igrid, ifacerecv
        INTEGER(intk) :: istart, istop, jstart, jstop, kstart, kstop

        igrid = recvconns(3, irecvconn)
        ifacerecv = recvconns(5, irecvconn)

        CALL start_and_stop(igrid, ifacerecv, istart, istop, &
            jstart, jstop, kstart, kstop, nplane, " ")

        box%igrid = igrid
        box%istart = istart
        box%istop = istop
        box%jstart = jstart
        box%jstop = jstop
        box%kstart = kstart
        box%kstop = kstop
        box%area = (istop-istart+1)*(jstop-jstart+1)*(kstop-kstart+1)
        box%ilevel = level(igrid)
        box%peer = recvconns(2, irecvconn)
        box%mask = box_mask(ifacerecv, nplane)
    END SUBROUTINE make_recvbox


    ! Copy between two grids of this rank for a connection of sendconns
    SUBROUTINE make_selfbox(isendconn, nplane, box)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: isendconn, nplane
        TYPE(selfbox_t), INTENT(out) :: box

        ! Local variables
        INTEGER(intk) :: igrid, igrid_d, ifacerecv, ifacesend
        INTEGER(intk) :: istart, istop, jstart, jstop, kstart, kstop
        INTEGER(intk) :: istart_d, istop_d, jstart_d, jstop_d, kstart_d, kstop_d
        INTEGER(intk) :: source_size, dest_size, ii

        igrid_d = sendconns(3, isendconn)
        igrid = sendconns(4, isendconn)
        ifacerecv = sendconns(5, isendconn)
        ifacesend = sendconns(6, isendconn)

        ! Source region
        CALL start_and_stop(igrid, facenbr(ifacerecv), istart, istop, &
            jstart, jstop, kstart, kstop, nplane, " ", nghost=1)
        CALL corr_start_stop(igrid, ifacesend, ifacerecv, &
            istart, istop, jstart, jstop, kstart, kstop, nplane, " ")

        ! Destination region
        CALL start_and_stop(igrid_d, ifacerecv, istart_d, istop_d, &
            jstart_d, jstop_d, kstart_d, kstop_d, nplane, " ")

        ! Sanity check of message length
        source_size = (istop-istart+1)*(jstop-jstart+1)*(kstop-kstart+1)
        dest_size = (istop_d-istart_d+1) &
            *(jstop_d-jstart_d+1)*(kstop_d-kstart_d+1)
        IF (source_size /= dest_size) THEN
            CALL errr(__FILE__, __LINE__)
        END IF

        box%igrid = igrid
        box%igrid_d = igrid_d
        CALL get_ip3(box%ip3, igrid)
        CALL get_ip3(box%ip3_d, igrid_d)
        CALL get_mgdims(box%kk, box%jj, ii, igrid)
        CALL get_mgdims(box%kk_d, box%jj_d, ii, igrid_d)
        box%istart_d = istart_d
        box%jstart_d = jstart_d
        box%kstart_d = kstart_d
        box%nj = jstop_d - jstart_d + 1
        box%nk = kstop_d - kstart_d + 1
        box%ioff = istart - istart_d
        box%joff = jstart - jstart_d
        box%koff = kstart - kstart_d
        box%area = dest_size
        box%ilevel = level(igrid_d)
        box%mask = box_mask(ifacerecv, nplane)
    END SUBROUTINE make_selfbox


    ! Pack the send buffer. One thread per value of the buffer: the buffer
    ! is dense, so the thread index is the position in the buffer.
    SUBROUTINE process_sendtasks(slot)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: slot

        ! Local variables
        ! none...

        ! Precheck to avoid kernel launch overhead
        IF (variants(slot)%nsendtotal == 0) THEN
            RETURN
        END IF

        CALL profile_range_push("process_sendtasks")

        CALL process_sendtasks_impl(variants(slot)%nsendact, &
            sendact(1, slot), nsendbox, sendbox, variants(slot)%nsendtotal, &
            f1%arr, f2%arr, f3%arr, f4%arr, f5%arr, f6%arr)

        CALL profile_range_pop()
    END SUBROUTINE process_sendtasks


    SUBROUTINE process_sendtasks_impl(nact, act, nbox, boxes, ntotal, &
            a1, a2, a3, a4, a5, a6)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nact
        TYPE(actbox_t), INTENT(in) :: act(nact)
        INTEGER(intk), INTENT(in) :: nbox
        TYPE(xbox_t), INTENT(in) :: boxes(nbox)
        INTEGER(intk), INTENT(in) :: ntotal
        REAL(realk), INTENT(in) :: a1(*), a2(*), a3(*), a4(*), a5(*), a6(*)

        ! Local variables
        INTEGER(intk) :: t, idx
        INTEGER(intk) :: ia, ib, igrid, ip3, kk, jj, ii, area, r, kf, c
        INTEGER(intk) :: nk, nj, i, j, k
        INTEGER(int32) :: fm, f

        !$omp target teams distribute parallel do private(ia, ib, igrid, &
        !$omp&  ip3, kk, jj, ii, area, r, kf, c, nk, nj, i, j, k, fm, f, idx)
        DO t = 0, ntotal - 1
            ! The box and the field of this value
            ia = find_act(nact, act, t)
            ib = act(ia)%ibox
            fm = act(ia)%fm
            area = boxes(ib)%area
            r = t - act(ia)%off
            kf = r / area
            c = r - kf*area
            f = nth_set_bit(fm, kf)

            ! The cell inside the box, k is the fastest index
            nk = boxes(ib)%kstop - boxes(ib)%kstart + 1
            nj = boxes(ib)%jstop - boxes(ib)%jstart + 1
            k = boxes(ib)%kstart + MOD(c, nk)
            j = boxes(ib)%jstart + MOD(c / nk, nj)
            i = boxes(ib)%istart + c / (nk*nj)

            igrid = boxes(ib)%igrid
            CALL get_ip3(ip3, igrid)
            CALL get_mgdims(kk, jj, ii, igrid)
            idx = ip3 + (k-1) + kk*((j-1) + jj*(i-1))

            sendbuf(t + 1) = pick_field(f, idx, a1, a2, a3, a4, a5, a6)
        END DO
        !$omp end target teams distribute parallel do
    END SUBROUTINE process_sendtasks_impl


    ! Unpack the receive buffer, the reverse of process_sendtasks
    SUBROUTINE process_recvtasks(slot)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: slot

        ! Local variables
        ! none...

        ! Precheck to avoid kernel launch overhead
        IF (variants(slot)%nrecvtotal == 0) THEN
            RETURN
        END IF

        CALL profile_range_push("process_recvtasks")

        CALL process_recvtasks_impl(variants(slot)%nrecvact, &
            recvact(1, slot), nrecvbox, recvbox, variants(slot)%nrecvtotal, &
            f1%arr, f2%arr, f3%arr, f4%arr, f5%arr, f6%arr)

        CALL profile_range_pop()
    END SUBROUTINE process_recvtasks


    SUBROUTINE process_recvtasks_impl(nact, act, nbox, boxes, ntotal, &
            a1, a2, a3, a4, a5, a6)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nact
        TYPE(actbox_t), INTENT(in) :: act(nact)
        INTEGER(intk), INTENT(in) :: nbox
        TYPE(xbox_t), INTENT(in) :: boxes(nbox)
        INTEGER(intk), INTENT(in) :: ntotal
        REAL(realk), INTENT(inout) :: a1(*), a2(*), a3(*), a4(*), a5(*), a6(*)

        ! Local variables
        INTEGER(intk) :: t, idx
        INTEGER(intk) :: ia, ib, igrid, ip3, kk, jj, ii, area, r, kf, c
        INTEGER(intk) :: nk, nj, i, j, k
        INTEGER(int32) :: fm, f

        !$omp target teams distribute parallel do private(ia, ib, igrid, &
        !$omp&  ip3, kk, jj, ii, area, r, kf, c, nk, nj, i, j, k, fm, f, idx)
        DO t = 0, ntotal - 1
            ! The box and the field of this value
            ia = find_act(nact, act, t)
            ib = act(ia)%ibox
            fm = act(ia)%fm
            area = boxes(ib)%area
            r = t - act(ia)%off
            kf = r / area
            c = r - kf*area
            f = nth_set_bit(fm, kf)

            ! The cell inside the box, k is the fastest index
            nk = boxes(ib)%kstop - boxes(ib)%kstart + 1
            nj = boxes(ib)%jstop - boxes(ib)%jstart + 1
            k = boxes(ib)%kstart + MOD(c, nk)
            j = boxes(ib)%jstart + MOD(c / nk, nj)
            i = boxes(ib)%istart + c / (nk*nj)

            igrid = boxes(ib)%igrid
            CALL get_ip3(ip3, igrid)
            CALL get_mgdims(kk, jj, ii, igrid)
            idx = ip3 + (k-1) + kk*((j-1) + jj*(i-1))

            CALL put_field(f, idx, recvbuf(t + 1), &
                a1, a2, a3, a4, a5, a6)
        END DO
        !$omp end target teams distribute parallel do
    END SUBROUTINE process_recvtasks_impl


    ! Copy data between grids of this rank. One thread per cell of the
    ! destination boxes of this call, which are one contiguous range.
    SUBROUTINE process_selftasks(slot, excluded, relax, reqf)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: slot
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf

        ! Local variables
        ! none...

        ! Precheck to avoid kernel launch overhead
        IF (variants(slot)%selflast < variants(slot)%selffirst) THEN
            RETURN
        END IF

        CALL profile_range_push("process_selftasks")

        CALL process_selftasks_impl(nselfbox, selfbox, cumself, &
            variants(slot)%selffirst, variants(slot)%selflast, &
            excluded, relax, reqf, &
            f1%arr, f2%arr, f3%arr, f4%arr, f5%arr, f6%arr)

        CALL profile_range_pop()
    END SUBROUTINE process_selftasks


    SUBROUTINE process_selftasks_impl(nbox, boxes, cum, tfirst, tlast, &
            excluded, relax, reqf, a1, a2, a3, a4, a5, a6)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nbox
        TYPE(selfbox_t), INTENT(in) :: boxes(nbox)
        INTEGER(intk), INTENT(in) :: cum(0:nbox)
        INTEGER(intk), INTENT(in) :: tfirst, tlast
        INTEGER(int32), INTENT(in) :: excluded, relax, reqf
        REAL(realk), INTENT(inout) :: a1(*), a2(*), a3(*), a4(*), a5(*), a6(*)

        ! Local variables
        INTEGER(intk) :: t, isrc, idst
        INTEGER(intk) :: ib, c, i, j, k
        INTEGER(int32) :: fm, f
        REAL(realk) :: val

        !$omp target teams distribute parallel do private(ib, c, i, j, k, &
        !$omp&  fm, f, isrc, idst, val)
        DO t = tfirst, tlast
            ib = find_box(nbox, cum, t)

            fm = box_fields(boxes(ib)%mask, excluded, relax, reqf)
            IF (fm /= 0) THEN
                ! The cell inside the destination box, k is the fastest index
                c = t - cum(ib-1) - 1
                k = boxes(ib)%kstart_d + MOD(c, boxes(ib)%nk)
                j = boxes(ib)%jstart_d + MOD(c / boxes(ib)%nk, boxes(ib)%nj)
                i = boxes(ib)%istart_d + c / (boxes(ib)%nk*boxes(ib)%nj)

                idst = boxes(ib)%ip3_d + (k-1) &
                    + boxes(ib)%kk_d*((j-1) + boxes(ib)%jj_d*(i-1))
                isrc = boxes(ib)%ip3 + (k + boxes(ib)%koff - 1) &
                    + boxes(ib)%kk*((j + boxes(ib)%joff - 1) &
                    + boxes(ib)%jj*(i + boxes(ib)%ioff - 1))

                DO f = 1, 6
                    IF (BTEST(fm, f-1)) THEN
                        val = pick_field(f, isrc, a1, a2, a3, a4, a5, a6)
                        CALL put_field(f, idst, val, a1, a2, a3, a4, a5, a6)
                    END IF
                END DO
            END IF
        END DO
        !$omp end target teams distribute parallel do
    END SUBROUTINE process_selftasks_impl


    ! Perform all non-blocking MPI Send calls based on the mpisendtasks
    !
    SUBROUTINE process_mpisend(nmpistasks, mpistasks)

        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nmpistasks
        TYPE(mpitask_t), INTENT(in) :: mpistasks(nmpistasks)

        ! Local variables
        INTEGER(int32) :: itask, iprocnbr, messagelength, sendcounter

        CALL profile_range_push("process_mpisend")

        ! Iterate over task and post all non-blocking MPI send calls
        DO itask = 1, nmpistasks

            iprocnbr      = INT(mpistasks(itask)%iprocnbr, int32)
            messagelength = INT(mpistasks(itask)%messagelength, int32)
            sendcounter   = INT(mpistasks(itask)%counter, int32)

            !$omp target data use_device_addr(sendbuf)
            CALL MPI_Isend(sendbuf(sendcounter + 1), messagelength, &
                mglet_mpi_real, iprocnbr, 1, MPI_COMM_WORLD, &
                sendreqs(itask))
            !$omp end target data
        END DO

        nsend = nmpistasks

        CALL profile_range_pop()
    END SUBROUTINE process_mpisend


    ! Perform all non-blocking MPI Recv calls based on the mpirecvtasks
    !
    SUBROUTINE process_mpirecv(nmpirtasks, mpirtasks)

        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: nmpirtasks
        TYPE(mpitask_t), INTENT(in) :: mpirtasks(nmpirtasks)

        ! Local variables
        INTEGER(int32) :: itask, iprocnbr, messagelength, recvcounter

        CALL profile_range_push("process_mpirecv")

        ! Iterate over task and post all non-blocking MPI recv calls
        DO itask = 1, nmpirtasks

            iprocnbr      = INT(mpirtasks(itask)%iprocnbr, int32)
            messagelength = INT(mpirtasks(itask)%messagelength, int32)
            recvcounter   = INT(mpirtasks(itask)%counter, int32)

            !$omp target data use_device_addr(recvbuf)
            CALL MPI_Irecv(recvbuf(recvcounter + 1), messagelength, &
                mglet_mpi_real, iprocnbr, 1, MPI_COMM_WORLD, recvreqs(itask))
            !$omp end target data

        END DO

        nrecv = nmpirtasks

        CALL profile_range_pop()
    END SUBROUTINE process_mpirecv

END MODULE conn_gpu_mod
