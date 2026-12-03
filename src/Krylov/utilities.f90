submodule (lightkrylov_basekrylov) krylov_utilities
    implicit none(type, external)
contains

    !----------------------------------------
    !-----     Permutation matrices     -----
    !----------------------------------------

    module procedure permcols_basis_rsp
        !! In-place column permutation `Q <- Q(perm)` by cycle decomposition: each cycle of
        !! length L is applied with L-1 calls to the `swap` hook. No work basis is needed, and
        !! no data is copied for types whose `swap` exchanges storage.
        character(len=*), parameter :: this_procedure = 'permcols_basis_rsp'
        logical :: done(size(Q))
        integer :: n, s, i, j

        ! Check that perm is a permutation of 1..size(Q).
        n = size(Q)
        if (size(perm) /= n) call stop_error("perm and Q have different sizes.", this_module, this_procedure)
        done = .false.
        do i = 1, n
            if (perm(i) < 1 .or. perm(i) > n) then
                call stop_error("perm has an out-of-range entry.", this_module, this_procedure)
            else if (done(perm(i))) then
                call stop_error("perm has a repeated entry.", this_module, this_procedure)
            endif
            done(perm(i)) = .true.
        enddo

        ! Follow each cycle s -> perm(s) -> perm(perm(s)) -> ... back to s.
        done = .false.
        do s = 1, n
            if (done(s)) cycle
            done(s) = .true.
            i = s ; j = perm(i)
            do while (j /= s)
                ! Q(i) receives its final content (old Q(perm(i))).
                call Q(i)%swap(Q(j))
                done(j) = .true.
                i = j ; j = perm(i)
            enddo
        enddo
    end procedure permcols_basis_rsp

    module procedure permcols_array_rsp
        Q = Q(:, perm)
    end procedure permcols_array_rsp
    module procedure permcols_basis_rdp
        !! In-place column permutation `Q <- Q(perm)` by cycle decomposition: each cycle of
        !! length L is applied with L-1 calls to the `swap` hook. No work basis is needed, and
        !! no data is copied for types whose `swap` exchanges storage.
        character(len=*), parameter :: this_procedure = 'permcols_basis_rdp'
        logical :: done(size(Q))
        integer :: n, s, i, j

        ! Check that perm is a permutation of 1..size(Q).
        n = size(Q)
        if (size(perm) /= n) call stop_error("perm and Q have different sizes.", this_module, this_procedure)
        done = .false.
        do i = 1, n
            if (perm(i) < 1 .or. perm(i) > n) then
                call stop_error("perm has an out-of-range entry.", this_module, this_procedure)
            else if (done(perm(i))) then
                call stop_error("perm has a repeated entry.", this_module, this_procedure)
            endif
            done(perm(i)) = .true.
        enddo

        ! Follow each cycle s -> perm(s) -> perm(perm(s)) -> ... back to s.
        done = .false.
        do s = 1, n
            if (done(s)) cycle
            done(s) = .true.
            i = s ; j = perm(i)
            do while (j /= s)
                ! Q(i) receives its final content (old Q(perm(i))).
                call Q(i)%swap(Q(j))
                done(j) = .true.
                i = j ; j = perm(i)
            enddo
        enddo
    end procedure permcols_basis_rdp

    module procedure permcols_array_rdp
        Q = Q(:, perm)
    end procedure permcols_array_rdp
    module procedure permcols_basis_csp
        !! In-place column permutation `Q <- Q(perm)` by cycle decomposition: each cycle of
        !! length L is applied with L-1 calls to the `swap` hook. No work basis is needed, and
        !! no data is copied for types whose `swap` exchanges storage.
        character(len=*), parameter :: this_procedure = 'permcols_basis_csp'
        logical :: done(size(Q))
        integer :: n, s, i, j

        ! Check that perm is a permutation of 1..size(Q).
        n = size(Q)
        if (size(perm) /= n) call stop_error("perm and Q have different sizes.", this_module, this_procedure)
        done = .false.
        do i = 1, n
            if (perm(i) < 1 .or. perm(i) > n) then
                call stop_error("perm has an out-of-range entry.", this_module, this_procedure)
            else if (done(perm(i))) then
                call stop_error("perm has a repeated entry.", this_module, this_procedure)
            endif
            done(perm(i)) = .true.
        enddo

        ! Follow each cycle s -> perm(s) -> perm(perm(s)) -> ... back to s.
        done = .false.
        do s = 1, n
            if (done(s)) cycle
            done(s) = .true.
            i = s ; j = perm(i)
            do while (j /= s)
                ! Q(i) receives its final content (old Q(perm(i))).
                call Q(i)%swap(Q(j))
                done(j) = .true.
                i = j ; j = perm(i)
            enddo
        enddo
    end procedure permcols_basis_csp

    module procedure permcols_array_csp
        Q = Q(:, perm)
    end procedure permcols_array_csp
    module procedure permcols_basis_cdp
        !! In-place column permutation `Q <- Q(perm)` by cycle decomposition: each cycle of
        !! length L is applied with L-1 calls to the `swap` hook. No work basis is needed, and
        !! no data is copied for types whose `swap` exchanges storage.
        character(len=*), parameter :: this_procedure = 'permcols_basis_cdp'
        logical :: done(size(Q))
        integer :: n, s, i, j

        ! Check that perm is a permutation of 1..size(Q).
        n = size(Q)
        if (size(perm) /= n) call stop_error("perm and Q have different sizes.", this_module, this_procedure)
        done = .false.
        do i = 1, n
            if (perm(i) < 1 .or. perm(i) > n) then
                call stop_error("perm has an out-of-range entry.", this_module, this_procedure)
            else if (done(perm(i))) then
                call stop_error("perm has a repeated entry.", this_module, this_procedure)
            endif
            done(perm(i)) = .true.
        enddo

        ! Follow each cycle s -> perm(s) -> perm(perm(s)) -> ... back to s.
        done = .false.
        do s = 1, n
            if (done(s)) cycle
            done(s) = .true.
            i = s ; j = perm(i)
            do while (j /= s)
                ! Q(i) receives its final content (old Q(perm(i))).
                call Q(i)%swap(Q(j))
                done(j) = .true.
                i = j ; j = perm(i)
            enddo
        enddo
    end procedure permcols_basis_cdp

    module procedure permcols_array_cdp
        Q = Q(:, perm)
    end procedure permcols_array_cdp

    module procedure invperm
        integer :: i, iostat
        character(len=100) :: errmsg
        allocate(inv_perm(size(perm)), source=0, stat=iostat, errmsg=errmsg)
        call check_allocation(iostat, errmsg, this_module, "invperm")
        inv_perm(perm) = [(i, i=1, size(perm))]
    end procedure invperm

    !----------------------------------------------
    !-----     Initialize Krylov subspace     -----
    !----------------------------------------------

    module procedure initialize_krylov_subspace_rsp
        integer :: p

        ! Zero-out X.
        call zero_basis(X)

        ! Deals with optional args.
        if(present(X0)) then
            p = size(X0)
            ! Initialize.
            call copy(X(:p), X0)
            ! Orthonormalize.
            call orthonormalize_basis(X(:p))
        endif
    end procedure initialize_krylov_subspace_rsp
    module procedure initialize_krylov_subspace_rdp
        integer :: p

        ! Zero-out X.
        call zero_basis(X)

        ! Deals with optional args.
        if(present(X0)) then
            p = size(X0)
            ! Initialize.
            call copy(X(:p), X0)
            ! Orthonormalize.
            call orthonormalize_basis(X(:p))
        endif
    end procedure initialize_krylov_subspace_rdp
    module procedure initialize_krylov_subspace_csp
        integer :: p

        ! Zero-out X.
        call zero_basis(X)

        ! Deals with optional args.
        if(present(X0)) then
            p = size(X0)
            ! Initialize.
            call copy(X(:p), X0)
            ! Orthonormalize.
            call orthonormalize_basis(X(:p))
        endif
    end procedure initialize_krylov_subspace_csp
    module procedure initialize_krylov_subspace_cdp
        integer :: p

        ! Zero-out X.
        call zero_basis(X)

        ! Deals with optional args.
        if(present(X0)) then
            p = size(X0)
            ! Initialize.
            call copy(X(:p), X0)
            ! Orthonormalize.
            call orthonormalize_basis(X(:p))
        endif
    end procedure initialize_krylov_subspace_cdp

    !-------------------------------------------------------
    !-----     Initialize random orthonormal basis     -----
    !-------------------------------------------------------

    module procedure initialize_random_orthonormal_basis_rsp
        integer :: p

        ! Fill with random data
        call rand_basis(X)

        ! Orthonormalize
        call orthonormalize_basis(X)
    end procedure initialize_random_orthonormal_basis_rsp
    module procedure initialize_random_orthonormal_basis_rdp
        integer :: p

        ! Fill with random data
        call rand_basis(X)

        ! Orthonormalize
        call orthonormalize_basis(X)
    end procedure initialize_random_orthonormal_basis_rdp
    module procedure initialize_random_orthonormal_basis_csp
        integer :: p

        ! Fill with random data
        call rand_basis(X)

        ! Orthonormalize
        call orthonormalize_basis(X)
    end procedure initialize_random_orthonormal_basis_csp
    module procedure initialize_random_orthonormal_basis_cdp
        integer :: p

        ! Fill with random data
        call rand_basis(X)

        ! Orthonormalize
        call orthonormalize_basis(X)
    end procedure initialize_random_orthonormal_basis_cdp

    !----------------------------------------
    !-----     Orthonormalize basis     -----
    !----------------------------------------

    module procedure orthonormalize_basis_rsp
        character(len=*), parameter :: this_procedure = 'orthonormalize_basis_rsp'
        real(sp) :: R(size(X),size(X))
        integer :: info

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! internals
        call qr(X, R, info)
        call check_info(info, 'qr', this_module, this_procedure)
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure orthonormalize_basis_rsp

    module procedure orthonormalize_basis_rdp
        character(len=*), parameter :: this_procedure = 'orthonormalize_basis_rdp'
        real(dp) :: R(size(X),size(X))
        integer :: info

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! internals
        call qr(X, R, info)
        call check_info(info, 'qr', this_module, this_procedure)
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure orthonormalize_basis_rdp

    module procedure orthonormalize_basis_csp
        character(len=*), parameter :: this_procedure = 'orthonormalize_basis_csp'
        complex(sp) :: R(size(X),size(X))
        integer :: info

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! internals
        call qr(X, R, info)
        call check_info(info, 'qr', this_module, this_procedure)
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure orthonormalize_basis_csp

    module procedure orthonormalize_basis_cdp
        character(len=*), parameter :: this_procedure = 'orthonormalize_basis_cdp'
        complex(dp) :: R(size(X),size(X))
        integer :: info

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! internals
        call qr(X, R, info)
        call check_info(info, 'qr', this_module, this_procedure)
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure orthonormalize_basis_cdp

    !---------------------------------------------------
    !-----     Check orthonormality of a basis     -----
    !---------------------------------------------------

    module procedure is_orthonormal_rsp
        real(sp), dimension(size(X), size(X)) :: G
        G = Gram(X)
        ortho = mnorm(G - eye(size(X), mold=one_rsp), "Fro") <= rtol_sp
    end procedure is_orthonormal_rsp

    module procedure is_orthonormal_rdp
        real(dp), dimension(size(X), size(X)) :: G
        G = Gram(X)
        ortho = mnorm(G - eye(size(X), mold=one_rdp), "Fro") <= rtol_dp
    end procedure is_orthonormal_rdp

    module procedure is_orthonormal_csp
        complex(sp), dimension(size(X), size(X)) :: G
        G = Gram(X)
        ortho = mnorm(G - eye(size(X), mold=one_csp), "Fro") <= rtol_sp
    end procedure is_orthonormal_csp

    module procedure is_orthonormal_cdp
        complex(dp), dimension(size(X), size(X)) :: G
        G = Gram(X)
        ortho = mnorm(G - eye(size(X), mold=one_cdp), "Fro") <= rtol_dp
    end procedure is_orthonormal_cdp

    !----------------------------------------------
    !-----     Biorthonormalize two bases     -----
    !----------------------------------------------

    module procedure biorthonormalize_bases_rsp
        character(len=*), parameter :: this_procedure = 'biorthonormalize_bases_rsp'
        !! SVD workspace
        integer  :: n, info_, nretain
        real(sp), allocatable  :: M(:,:), U(:,:), VT(:,:)
        real(sp), allocatable :: S(:)
        real(sp) :: tol_

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Check sizes.
        if (size(X) /= size(Y)) then
            call stop_error("Krylov bases X and Y have different sizes.", &
                              & this_module, this_procedure)
        endif

        ! handle optional tol
        tol_ = optval(tol, atol_sp)
        n = size(X)

        ! compute SVD of inner product matrix
        allocate(M(n, n), source=zero_rsp)
        M = innerprod(Y, X)
        allocate(S(n), source=zero_rsp)
        allocate(U(n, n), VT(n, n), source=zero_rsp)
        call svd(M, S, U, VT)

        ! count + renormalize retained singular values; zero the rest
        nretain = count(S > tol_ * S(1))
        call check_info(merge(-1, 0, nretain == 0), 'biorthonormalize_bases', &
            & this_module, this_procedure)
        S(:nretain) = one_rsp / sqrt(S(:nretain))
        S(nretain+1:) = zero_rsp

        ! apply symmetric transformation in-place
        block
            class(abstract_vector_rsp), allocatable, target :: wloc(:)
            class(abstract_vector_rsp), pointer :: Xwrk(:)
            integer :: iostat, i
            character(len=100) :: errmsg
            if (present(work)) then
               call prepare_workspace(work, nretain, X(1), this_module, this_procedure)
               Xwrk => work(1:nretain)
            else
               allocate(wloc(nretain), mold=X(1), stat=iostat, errmsg=errmsg)
               call check_allocation(iostat, errmsg, this_module, this_procedure)
               call init_like_basis(wloc, X(1))
               Xwrk => wloc
            endif
            call linear_combination(Xwrk, X, matmul(hermitian(VT(:nretain, :)), diag(S(:nretain))))
            do i = 1, nretain
               call X(i)%swap(Xwrk(i))
            end do
            call zero_basis(X(nretain+1:))
            call linear_combination(Xwrk, Y, matmul(U(:, :nretain), diag(S(:nretain))))
            do i = 1, nretain
               call Y(i)%swap(Xwrk(i))
            enddo
            call zero_basis(Y(nretain+1:))
            if (.not. present(work)) then
               call free_basis(wloc) ; deallocate(wloc)
            endif
            nullify(Xwrk)
        end block

        if (present(info)) info = nretain
        if (time_lightkrylov()) call timer%stop(this_procedure)

    end procedure biorthonormalize_bases_rsp

    module procedure biorthonormalize_bases_rdp
        character(len=*), parameter :: this_procedure = 'biorthonormalize_bases_rdp'
        !! SVD workspace
        integer  :: n, info_, nretain
        real(dp), allocatable  :: M(:,:), U(:,:), VT(:,:)
        real(dp), allocatable :: S(:)
        real(dp) :: tol_

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Check sizes.
        if (size(X) /= size(Y)) then
            call stop_error("Krylov bases X and Y have different sizes.", &
                              & this_module, this_procedure)
        endif

        ! handle optional tol
        tol_ = optval(tol, atol_dp)
        n = size(X)

        ! compute SVD of inner product matrix
        allocate(M(n, n), source=zero_rdp)
        M = innerprod(Y, X)
        allocate(S(n), source=zero_rdp)
        allocate(U(n, n), VT(n, n), source=zero_rdp)
        call svd(M, S, U, VT)

        ! count + renormalize retained singular values; zero the rest
        nretain = count(S > tol_ * S(1))
        call check_info(merge(-1, 0, nretain == 0), 'biorthonormalize_bases', &
            & this_module, this_procedure)
        S(:nretain) = one_rdp / sqrt(S(:nretain))
        S(nretain+1:) = zero_rdp

        ! apply symmetric transformation in-place
        block
            class(abstract_vector_rdp), allocatable, target :: wloc(:)
            class(abstract_vector_rdp), pointer :: Xwrk(:)
            integer :: iostat, i
            character(len=100) :: errmsg
            if (present(work)) then
               call prepare_workspace(work, nretain, X(1), this_module, this_procedure)
               Xwrk => work(1:nretain)
            else
               allocate(wloc(nretain), mold=X(1), stat=iostat, errmsg=errmsg)
               call check_allocation(iostat, errmsg, this_module, this_procedure)
               call init_like_basis(wloc, X(1))
               Xwrk => wloc
            endif
            call linear_combination(Xwrk, X, matmul(hermitian(VT(:nretain, :)), diag(S(:nretain))))
            do i = 1, nretain
               call X(i)%swap(Xwrk(i))
            end do
            call zero_basis(X(nretain+1:))
            call linear_combination(Xwrk, Y, matmul(U(:, :nretain), diag(S(:nretain))))
            do i = 1, nretain
               call Y(i)%swap(Xwrk(i))
            enddo
            call zero_basis(Y(nretain+1:))
            if (.not. present(work)) then
               call free_basis(wloc) ; deallocate(wloc)
            endif
            nullify(Xwrk)
        end block

        if (present(info)) info = nretain
        if (time_lightkrylov()) call timer%stop(this_procedure)

    end procedure biorthonormalize_bases_rdp

    module procedure biorthonormalize_bases_csp
        character(len=*), parameter :: this_procedure = 'biorthonormalize_bases_csp'
        !! SVD workspace
        integer  :: n, info_, nretain
        complex(sp), allocatable  :: M(:,:), U(:,:), VT(:,:)
        real(sp), allocatable :: S(:)
        real(sp) :: tol_

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Check sizes.
        if (size(X) /= size(Y)) then
            call stop_error("Krylov bases X and Y have different sizes.", &
                              & this_module, this_procedure)
        endif

        ! handle optional tol
        tol_ = optval(tol, atol_sp)
        n = size(X)

        ! compute SVD of inner product matrix
        allocate(M(n, n), source=zero_csp)
        M = innerprod(Y, X)
        allocate(S(n), source=zero_rsp)
        allocate(U(n, n), VT(n, n), source=zero_csp)
        call svd(M, S, U, VT)

        ! count + renormalize retained singular values; zero the rest
        nretain = count(S > tol_ * S(1))
        call check_info(merge(-1, 0, nretain == 0), 'biorthonormalize_bases', &
            & this_module, this_procedure)
        S(:nretain) = one_rsp / sqrt(S(:nretain))
        S(nretain+1:) = zero_rsp

        ! apply symmetric transformation in-place
        block
            class(abstract_vector_csp), allocatable, target :: wloc(:)
            class(abstract_vector_csp), pointer :: Xwrk(:)
            integer :: iostat, i
            character(len=100) :: errmsg
            if (present(work)) then
               call prepare_workspace(work, nretain, X(1), this_module, this_procedure)
               Xwrk => work(1:nretain)
            else
               allocate(wloc(nretain), mold=X(1), stat=iostat, errmsg=errmsg)
               call check_allocation(iostat, errmsg, this_module, this_procedure)
               call init_like_basis(wloc, X(1))
               Xwrk => wloc
            endif
            call linear_combination(Xwrk, X, matmul(hermitian(VT(:nretain, :)), diag(S(:nretain))))
            do i = 1, nretain
               call X(i)%swap(Xwrk(i))
            end do
            call zero_basis(X(nretain+1:))
            call linear_combination(Xwrk, Y, matmul(U(:, :nretain), diag(S(:nretain))))
            do i = 1, nretain
               call Y(i)%swap(Xwrk(i))
            enddo
            call zero_basis(Y(nretain+1:))
            if (.not. present(work)) then
               call free_basis(wloc) ; deallocate(wloc)
            endif
            nullify(Xwrk)
        end block

        if (present(info)) info = nretain
        if (time_lightkrylov()) call timer%stop(this_procedure)

    end procedure biorthonormalize_bases_csp

    module procedure biorthonormalize_bases_cdp
        character(len=*), parameter :: this_procedure = 'biorthonormalize_bases_cdp'
        !! SVD workspace
        integer  :: n, info_, nretain
        complex(dp), allocatable  :: M(:,:), U(:,:), VT(:,:)
        real(dp), allocatable :: S(:)
        real(dp) :: tol_

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Check sizes.
        if (size(X) /= size(Y)) then
            call stop_error("Krylov bases X and Y have different sizes.", &
                              & this_module, this_procedure)
        endif

        ! handle optional tol
        tol_ = optval(tol, atol_dp)
        n = size(X)

        ! compute SVD of inner product matrix
        allocate(M(n, n), source=zero_cdp)
        M = innerprod(Y, X)
        allocate(S(n), source=zero_rdp)
        allocate(U(n, n), VT(n, n), source=zero_cdp)
        call svd(M, S, U, VT)

        ! count + renormalize retained singular values; zero the rest
        nretain = count(S > tol_ * S(1))
        call check_info(merge(-1, 0, nretain == 0), 'biorthonormalize_bases', &
            & this_module, this_procedure)
        S(:nretain) = one_rdp / sqrt(S(:nretain))
        S(nretain+1:) = zero_rdp

        ! apply symmetric transformation in-place
        block
            class(abstract_vector_cdp), allocatable, target :: wloc(:)
            class(abstract_vector_cdp), pointer :: Xwrk(:)
            integer :: iostat, i
            character(len=100) :: errmsg
            if (present(work)) then
               call prepare_workspace(work, nretain, X(1), this_module, this_procedure)
               Xwrk => work(1:nretain)
            else
               allocate(wloc(nretain), mold=X(1), stat=iostat, errmsg=errmsg)
               call check_allocation(iostat, errmsg, this_module, this_procedure)
               call init_like_basis(wloc, X(1))
               Xwrk => wloc
            endif
            call linear_combination(Xwrk, X, matmul(hermitian(VT(:nretain, :)), diag(S(:nretain))))
            do i = 1, nretain
               call X(i)%swap(Xwrk(i))
            end do
            call zero_basis(X(nretain+1:))
            call linear_combination(Xwrk, Y, matmul(U(:, :nretain), diag(S(:nretain))))
            do i = 1, nretain
               call Y(i)%swap(Xwrk(i))
            enddo
            call zero_basis(Y(nretain+1:))
            if (.not. present(work)) then
               call free_basis(wloc) ; deallocate(wloc)
            endif
            nullify(Xwrk)
        end block

        if (present(info)) info = nretain
        if (time_lightkrylov()) call timer%stop(this_procedure)

    end procedure biorthonormalize_bases_cdp

end submodule krylov_utilities