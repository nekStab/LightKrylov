submodule (lightkrylov_iterativesolvers) gmres_solver
    use stdlib_strings, only: padr
    use stdlib_linalg_lapack, only: trtrs
    implicit none(type, external)
contains

    !----------------------------------------
    !-----     Options and Metadata     -----
    !----------------------------------------

    module procedure print_gmres_sp
        ! internals
        character(len=*), parameter :: this_procedure = 'print_gmres_sp'
        integer :: i
        logical :: ifreset, ifverbose
        character(len=128) :: msg

        ifreset   = optval(reset_counters, .false.)
        ifverbose = optval(verbose, .false.)

        write(msg,'(A30,I6,"  (",I6,"/",I3,")")') padr('Iterations   (inner/outer): ', 30), &
                  & self%n_iter, self%n_inner, self%n_outer
        call log_message(msg, this_module, this_procedure)
        if (ifverbose) then
            write(msg,'(14X,A15)') 'Residual'
            call log_message(msg, this_module, this_procedure)
            write(msg,'(A14,ES15.8)') '   INIT:', self%res(1)
            call log_message(msg, this_module, this_procedure)
            do i = 1, self%n_iter
               write(msg,'(A,I3,A,E20.8)') '   Step ', i, ': ', self%res(i)
               call log_message(msg, this_module, this_procedure)
            end do
        else
            write(msg,'(A30,I20)') padr('Number of records: ', 30), size(self%res)
            call log_message(msg, this_module, this_procedure)
            write(msg,'(A30,E20.8)') padr('Residual: ', 30), self%res(size(self%res))
            call log_message(msg, this_module, this_procedure)
        end if
        if (self%converged) then
            call log_message('Status: CONVERGED', this_module, this_procedure)
        else
            call log_message('Status: NOT CONVERGED', this_module, this_procedure)
        end if
        if (ifreset) call self%reset()
    end procedure print_gmres_sp

    module procedure reset_gmres_sp
        self%n_iter = 0
        self%n_inner = 0
        self%n_outer = 0
        self%converged = .false.
        self%info = 0
        if (allocated(self%res)) deallocate(self%res)
    end procedure reset_gmres_sp

    module procedure print_gmres_dp
        ! internals
        character(len=*), parameter :: this_procedure = 'print_gmres_dp'
        integer :: i
        logical :: ifreset, ifverbose
        character(len=128) :: msg

        ifreset   = optval(reset_counters, .false.)
        ifverbose = optval(verbose, .false.)

        write(msg,'(A30,I6,"  (",I6,"/",I3,")")') padr('Iterations   (inner/outer): ', 30), &
                  & self%n_iter, self%n_inner, self%n_outer
        call log_message(msg, this_module, this_procedure)
        if (ifverbose) then
            write(msg,'(14X,A15)') 'Residual'
            call log_message(msg, this_module, this_procedure)
            write(msg,'(A14,ES15.8)') '   INIT:', self%res(1)
            call log_message(msg, this_module, this_procedure)
            do i = 1, self%n_iter
               write(msg,'(A,I3,A,E20.8)') '   Step ', i, ': ', self%res(i)
               call log_message(msg, this_module, this_procedure)
            end do
        else
            write(msg,'(A30,I20)') padr('Number of records: ', 30), size(self%res)
            call log_message(msg, this_module, this_procedure)
            write(msg,'(A30,E20.8)') padr('Residual: ', 30), self%res(size(self%res))
            call log_message(msg, this_module, this_procedure)
        end if
        if (self%converged) then
            call log_message('Status: CONVERGED', this_module, this_procedure)
        else
            call log_message('Status: NOT CONVERGED', this_module, this_procedure)
        end if
        if (ifreset) call self%reset()
    end procedure print_gmres_dp

    module procedure reset_gmres_dp
        self%n_iter = 0
        self%n_inner = 0
        self%n_outer = 0
        self%converged = .false.
        self%info = 0
        if (allocated(self%res)) deallocate(self%res)
    end procedure reset_gmres_dp

    !----------------------------------------------------
    !-----     GMRES SOLVERS FOR ABSTRACT TYPES     -----
    !----------------------------------------------------

    module procedure gmres_rsp
       ! Options.
        integer :: kdim, maxiter
        real(sp) :: tol, rtol_, atol_
        logical :: trans
        type(gmres_sp_opts)     :: opts
        type(gmres_sp_metadata) :: gmres_meta

        ! Workspace: work vector and Krylov subspace (pointers into `work` or into `wloc`).
        class(abstract_vector_rsp), allocatable, target :: wloc(:)
        class(abstract_vector_rsp), pointer :: wrk, V(:)
        integer :: nwork
        ! Hessenberg matrix.
        real(sp), allocatable :: H(:, :)
        ! Least-squares variables.
        real(sp), target, allocatable :: e(:)
        real(sp), pointer :: y(:, :)
        real(sp) :: beta
        ! Givens rotations.
        real(sp), allocatable :: c(:), s(:)

        ! Miscellaneous.
        character(len=*), parameter :: this_procedure = 'gmres_rsp'
        integer :: k, iostat
        character(len=256) :: msg

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! Deals with the optional args.
        rtol_ = optval(rtol, rtol_sp)
        atol_ = optval(atol, atol_sp)
        if (present(options)) then
            select type (options)
            type is (gmres_sp_opts)
                opts = options
            class default
                call type_error('options','gmres_sp_opts','IN',this_module,this_procedure)
            end select
        else
            opts = gmres_sp_opts()
        endif

        kdim  = opts%kdim ; maxiter = opts%maxiter
        tol   = atol_ + rtol_ * b%norm()
        trans = optval(transpose, .false.)

        ! Workspace: user-provided, or allocated here and released at exit.
        nwork = gmres_work_size(kdim)
        if (present(work)) then
            call prepare_workspace(work, nwork, b, this_module, this_procedure)
            wrk => work(1) ; V => work(2:nwork)
        else
            allocate(wloc(nwork), mold=b, stat=iostat, errmsg=msg)
            call check_allocation(iostat, msg, this_module, this_procedure)
            call init_like_basis(wloc, b)
            wrk => wloc(1) ; V => wloc(2:nwork)
        endif
        call wrk%zero()
        call zero_basis(V)
        allocate(H(kdim+1, kdim), source=zero_rsp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(e(kdim+1), source=zero_rsp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(c(kdim), source=zero_rsp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(s(kdim), source=zero_rsp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)

        ! Initialize metadata and & reset matvec counter
        gmres_meta = gmres_sp_metadata() ; gmres_meta%converged = .false.
        call A%reset_counter(trans, 'gmres%init')

        info = 0
        associate(ifprecond => present(preconditioner))
        do while ((.not. gmres_meta%converged) .and. (gmres_meta%n_outer <= maxiter))
            !> Initialize data
            H = 0.0_sp ; call zero_basis(V)
            if (x%norm() /= 0.0_sp) then
                if (trans) then
                    call A%apply_rmatvec(x, V(1))
                else
                    call A%apply_matvec(x, V(1))
                endif
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()
            e = 0.0_sp ; beta = V(1)%norm() ; e(1) = beta
            call V(1)%scal(one_rsp/beta)
            c = 0.0_sp ; s = 0.0_sp
            if (gmres_meta%n_outer == 0) then
               allocate(gmres_meta%res(1), source=abs(beta), stat=iostat, errmsg=msg)
               call check_allocation(iostat, msg, this_module, this_procedure)
               write(msg,'(2(A,ES11.4))') 'GMRES(k)   init step     : |res|= ', &
                        & abs(beta), ', tol= ', tol
               call log_information(msg, this_module, this_procedure)
            end if

            gmres_iter: do k = 1, kdim
                !> Preconditioner.
                call copy(wrk, V(k)) ; if (ifprecond) call preconditioner%apply(wrk, k, beta, tol)

                !-----------------------------------------
                !-----     Arnoldi factorization     -----
                !-----------------------------------------
                !> Matrix vector product.
                if (trans) then
                    call A%apply_rmatvec(wrk, V(k+1))
                else
                    call A%apply_matvec(wrk, V(k+1))
                endif
                !> Orthogonalization + Hessenberg update.
                call double_gram_schmidt_step(V(k+1), V(:k), info, &
                                              if_chk_orthonormal=.false., beta=H(:k, k))
                call check_info(info, 'double_gram_schmidt_step', this_module, this_procedure)
                !> Update Hessenberg matrix and normalize residual Krylov vector.
                H(k+1, k) = V(k+1)%norm()
                if (abs(H(k+1, k)) > tol) call V(k+1)%scal(one_rsp / H(k+1, k))

                !-----------------------------------------
                !-----     Least-Squares Problem     -----
                !-----------------------------------------
                !> Apply Givens rotations to the Hessenberg matrix.
                call apply_givens_rotation(H(:k+1, k), c(:k), s(:k))
                !> Update the right-hand side vector accordingly.
                e(k+1) = -s(k)*e(k) ; e(k) = c(k)*e(k)
                !> Least-squares residual.
                beta = abs(e(k+1))

                ! Save metadata.
                gmres_meta%n_iter  = gmres_meta%n_iter + 1
                gmres_meta%n_inner = gmres_meta%n_inner + 1
                gmres_meta%res     = [ gmres_meta%res, abs(beta) ]

                ! Check convergence.
                write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k)   inner step ', k, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
                call log_information(msg, this_module, this_procedure)

                if (abs(beta) < tol) gmres_meta%converged = .true.
                if (gmres_meta%converged) exit gmres_iter
            enddo gmres_iter

            ! Update solution.
            k = min(k, kdim)
            y(1:k, 1:1) => e(:k) ; call trtrs("u", "n", "n", k, 1, H(:k, :k), k, y, k, info)
            ! dx = V e, computed in the (idle) work vector to avoid an allocation per restart.
            call linear_combination(wrk, V(:k), e(:k))
            if (ifprecond) call preconditioner%apply(wrk)
            call x%add(wrk)

            ! Recompute residual for sanity check.
            if (trans) then
                call A%apply_rmatvec(x, V(1))
            else
                call A%apply_matvec(x, V(1))
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()

            ! Initialize new starting Krylov vector if needed.
            beta = V(1)%norm()
            if (abs(beta) > 0.0_sp) call V(1)%scal(one_rsp / beta)

            ! Save metadata.
            gmres_meta%n_iter  = gmres_meta%n_iter + 1
            gmres_meta%n_outer = gmres_meta%n_outer + 1
            gmres_meta%res = [ gmres_meta%res, abs(beta) ]

            write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k) outer step   ', gmres_meta%n_outer, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
            call log_information(msg, this_module, this_procedure)

            ! Exit gmres if desired accuracy is reached.
            if (abs(beta) < tol) then
               gmres_meta%converged = .true.
               exit
            end if
        enddo
        end associate

        ! Returns the number of iterations if converged
        if (gmres_meta%converged) then
            info = gmres_meta%n_iter
        else
            info = -gmres_meta%n_iter
        end if
        gmres_meta%info = info

        if (opts%if_print_metadata) call gmres_meta%print()

        ! Set metadata output
        if (present(meta)) then
            select type(meta)
            type is (gmres_sp_metadata)
                meta = gmres_meta
            class default
                call type_error('meta','gmres_sp_metadata','OUT',this_module,this_procedure)
            end select
        end if

        ! Cleanup (a caller-provided workspace is never freed here).
        if (.not. present(work)) call free_basis(wloc)
        nullify(wrk, V)

        call A%reset_counter(trans, 'gmres%post')
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure gmres_rsp

    module procedure gmres_rdp
       ! Options.
        integer :: kdim, maxiter
        real(dp) :: tol, rtol_, atol_
        logical :: trans
        type(gmres_dp_opts)     :: opts
        type(gmres_dp_metadata) :: gmres_meta

        ! Workspace: work vector and Krylov subspace (pointers into `work` or into `wloc`).
        class(abstract_vector_rdp), allocatable, target :: wloc(:)
        class(abstract_vector_rdp), pointer :: wrk, V(:)
        integer :: nwork
        ! Hessenberg matrix.
        real(dp), allocatable :: H(:, :)
        ! Least-squares variables.
        real(dp), target, allocatable :: e(:)
        real(dp), pointer :: y(:, :)
        real(dp) :: beta
        ! Givens rotations.
        real(dp), allocatable :: c(:), s(:)

        ! Miscellaneous.
        character(len=*), parameter :: this_procedure = 'gmres_rdp'
        integer :: k, iostat
        character(len=256) :: msg

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! Deals with the optional args.
        rtol_ = optval(rtol, rtol_dp)
        atol_ = optval(atol, atol_dp)
        if (present(options)) then
            select type (options)
            type is (gmres_dp_opts)
                opts = options
            class default
                call type_error('options','gmres_dp_opts','IN',this_module,this_procedure)
            end select
        else
            opts = gmres_dp_opts()
        endif

        kdim  = opts%kdim ; maxiter = opts%maxiter
        tol   = atol_ + rtol_ * b%norm()
        trans = optval(transpose, .false.)

        ! Workspace: user-provided, or allocated here and released at exit.
        nwork = gmres_work_size(kdim)
        if (present(work)) then
            call prepare_workspace(work, nwork, b, this_module, this_procedure)
            wrk => work(1) ; V => work(2:nwork)
        else
            allocate(wloc(nwork), mold=b, stat=iostat, errmsg=msg)
            call check_allocation(iostat, msg, this_module, this_procedure)
            call init_like_basis(wloc, b)
            wrk => wloc(1) ; V => wloc(2:nwork)
        endif
        call wrk%zero()
        call zero_basis(V)
        allocate(H(kdim+1, kdim), source=zero_rdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(e(kdim+1), source=zero_rdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(c(kdim), source=zero_rdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(s(kdim), source=zero_rdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)

        ! Initialize metadata and & reset matvec counter
        gmres_meta = gmres_dp_metadata() ; gmres_meta%converged = .false.
        call A%reset_counter(trans, 'gmres%init')

        info = 0
        associate(ifprecond => present(preconditioner))
        do while ((.not. gmres_meta%converged) .and. (gmres_meta%n_outer <= maxiter))
            !> Initialize data
            H = 0.0_dp ; call zero_basis(V)
            if (x%norm() /= 0.0_dp) then
                if (trans) then
                    call A%apply_rmatvec(x, V(1))
                else
                    call A%apply_matvec(x, V(1))
                endif
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()
            e = 0.0_dp ; beta = V(1)%norm() ; e(1) = beta
            call V(1)%scal(one_rdp/beta)
            c = 0.0_dp ; s = 0.0_dp
            if (gmres_meta%n_outer == 0) then
               allocate(gmres_meta%res(1), source=abs(beta), stat=iostat, errmsg=msg)
               call check_allocation(iostat, msg, this_module, this_procedure)
               write(msg,'(2(A,ES11.4))') 'GMRES(k)   init step     : |res|= ', &
                        & abs(beta), ', tol= ', tol
               call log_information(msg, this_module, this_procedure)
            end if

            gmres_iter: do k = 1, kdim
                !> Preconditioner.
                call copy(wrk, V(k)) ; if (ifprecond) call preconditioner%apply(wrk, k, beta, tol)

                !-----------------------------------------
                !-----     Arnoldi factorization     -----
                !-----------------------------------------
                !> Matrix vector product.
                if (trans) then
                    call A%apply_rmatvec(wrk, V(k+1))
                else
                    call A%apply_matvec(wrk, V(k+1))
                endif
                !> Orthogonalization + Hessenberg update.
                call double_gram_schmidt_step(V(k+1), V(:k), info, &
                                              if_chk_orthonormal=.false., beta=H(:k, k))
                call check_info(info, 'double_gram_schmidt_step', this_module, this_procedure)
                !> Update Hessenberg matrix and normalize residual Krylov vector.
                H(k+1, k) = V(k+1)%norm()
                if (abs(H(k+1, k)) > tol) call V(k+1)%scal(one_rdp / H(k+1, k))

                !-----------------------------------------
                !-----     Least-Squares Problem     -----
                !-----------------------------------------
                !> Apply Givens rotations to the Hessenberg matrix.
                call apply_givens_rotation(H(:k+1, k), c(:k), s(:k))
                !> Update the right-hand side vector accordingly.
                e(k+1) = -s(k)*e(k) ; e(k) = c(k)*e(k)
                !> Least-squares residual.
                beta = abs(e(k+1))

                ! Save metadata.
                gmres_meta%n_iter  = gmres_meta%n_iter + 1
                gmres_meta%n_inner = gmres_meta%n_inner + 1
                gmres_meta%res     = [ gmres_meta%res, abs(beta) ]

                ! Check convergence.
                write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k)   inner step ', k, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
                call log_information(msg, this_module, this_procedure)

                if (abs(beta) < tol) gmres_meta%converged = .true.
                if (gmres_meta%converged) exit gmres_iter
            enddo gmres_iter

            ! Update solution.
            k = min(k, kdim)
            y(1:k, 1:1) => e(:k) ; call trtrs("u", "n", "n", k, 1, H(:k, :k), k, y, k, info)
            ! dx = V e, computed in the (idle) work vector to avoid an allocation per restart.
            call linear_combination(wrk, V(:k), e(:k))
            if (ifprecond) call preconditioner%apply(wrk)
            call x%add(wrk)

            ! Recompute residual for sanity check.
            if (trans) then
                call A%apply_rmatvec(x, V(1))
            else
                call A%apply_matvec(x, V(1))
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()

            ! Initialize new starting Krylov vector if needed.
            beta = V(1)%norm()
            if (abs(beta) > 0.0_dp) call V(1)%scal(one_rdp / beta)

            ! Save metadata.
            gmres_meta%n_iter  = gmres_meta%n_iter + 1
            gmres_meta%n_outer = gmres_meta%n_outer + 1
            gmres_meta%res = [ gmres_meta%res, abs(beta) ]

            write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k) outer step   ', gmres_meta%n_outer, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
            call log_information(msg, this_module, this_procedure)

            ! Exit gmres if desired accuracy is reached.
            if (abs(beta) < tol) then
               gmres_meta%converged = .true.
               exit
            end if
        enddo
        end associate

        ! Returns the number of iterations if converged
        if (gmres_meta%converged) then
            info = gmres_meta%n_iter
        else
            info = -gmres_meta%n_iter
        end if
        gmres_meta%info = info

        if (opts%if_print_metadata) call gmres_meta%print()

        ! Set metadata output
        if (present(meta)) then
            select type(meta)
            type is (gmres_dp_metadata)
                meta = gmres_meta
            class default
                call type_error('meta','gmres_dp_metadata','OUT',this_module,this_procedure)
            end select
        end if

        ! Cleanup (a caller-provided workspace is never freed here).
        if (.not. present(work)) call free_basis(wloc)
        nullify(wrk, V)

        call A%reset_counter(trans, 'gmres%post')
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure gmres_rdp

    module procedure gmres_csp
       ! Options.
        integer :: kdim, maxiter
        real(sp) :: tol, rtol_, atol_
        logical :: trans
        type(gmres_sp_opts)     :: opts
        type(gmres_sp_metadata) :: gmres_meta

        ! Workspace: work vector and Krylov subspace (pointers into `work` or into `wloc`).
        class(abstract_vector_csp), allocatable, target :: wloc(:)
        class(abstract_vector_csp), pointer :: wrk, V(:)
        integer :: nwork
        ! Hessenberg matrix.
        complex(sp), allocatable :: H(:, :)
        ! Least-squares variables.
        complex(sp), target, allocatable :: e(:)
        complex(sp), pointer :: y(:, :)
        real(sp) :: beta
        ! Givens rotations.
        complex(sp), allocatable :: c(:), s(:)

        ! Miscellaneous.
        character(len=*), parameter :: this_procedure = 'gmres_csp'
        integer :: k, iostat
        character(len=256) :: msg

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! Deals with the optional args.
        rtol_ = optval(rtol, rtol_sp)
        atol_ = optval(atol, atol_sp)
        if (present(options)) then
            select type (options)
            type is (gmres_sp_opts)
                opts = options
            class default
                call type_error('options','gmres_sp_opts','IN',this_module,this_procedure)
            end select
        else
            opts = gmres_sp_opts()
        endif

        kdim  = opts%kdim ; maxiter = opts%maxiter
        tol   = atol_ + rtol_ * b%norm()
        trans = optval(transpose, .false.)

        ! Workspace: user-provided, or allocated here and released at exit.
        nwork = gmres_work_size(kdim)
        if (present(work)) then
            call prepare_workspace(work, nwork, b, this_module, this_procedure)
            wrk => work(1) ; V => work(2:nwork)
        else
            allocate(wloc(nwork), mold=b, stat=iostat, errmsg=msg)
            call check_allocation(iostat, msg, this_module, this_procedure)
            call init_like_basis(wloc, b)
            wrk => wloc(1) ; V => wloc(2:nwork)
        endif
        call wrk%zero()
        call zero_basis(V)
        allocate(H(kdim+1, kdim), source=zero_csp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(e(kdim+1), source=zero_csp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(c(kdim), source=zero_csp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(s(kdim), source=zero_csp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)

        ! Initialize metadata and & reset matvec counter
        gmres_meta = gmres_sp_metadata() ; gmres_meta%converged = .false.
        call A%reset_counter(trans, 'gmres%init')

        info = 0
        associate(ifprecond => present(preconditioner))
        do while ((.not. gmres_meta%converged) .and. (gmres_meta%n_outer <= maxiter))
            !> Initialize data
            H = 0.0_sp ; call zero_basis(V)
            if (x%norm() /= 0.0_sp) then
                if (trans) then
                    call A%apply_rmatvec(x, V(1))
                else
                    call A%apply_matvec(x, V(1))
                endif
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()
            e = 0.0_sp ; beta = V(1)%norm() ; e(1) = beta
            call V(1)%scal(one_csp/beta)
            c = 0.0_sp ; s = 0.0_sp
            if (gmres_meta%n_outer == 0) then
               allocate(gmres_meta%res(1), source=abs(beta), stat=iostat, errmsg=msg)
               call check_allocation(iostat, msg, this_module, this_procedure)
               write(msg,'(2(A,ES11.4))') 'GMRES(k)   init step     : |res|= ', &
                        & abs(beta), ', tol= ', tol
               call log_information(msg, this_module, this_procedure)
            end if

            gmres_iter: do k = 1, kdim
                !> Preconditioner.
                call copy(wrk, V(k)) ; if (ifprecond) call preconditioner%apply(wrk, k, beta, tol)

                !-----------------------------------------
                !-----     Arnoldi factorization     -----
                !-----------------------------------------
                !> Matrix vector product.
                if (trans) then
                    call A%apply_rmatvec(wrk, V(k+1))
                else
                    call A%apply_matvec(wrk, V(k+1))
                endif
                !> Orthogonalization + Hessenberg update.
                call double_gram_schmidt_step(V(k+1), V(:k), info, &
                                              if_chk_orthonormal=.false., beta=H(:k, k))
                call check_info(info, 'double_gram_schmidt_step', this_module, this_procedure)
                !> Update Hessenberg matrix and normalize residual Krylov vector.
                H(k+1, k) = V(k+1)%norm()
                if (abs(H(k+1, k)) > tol) call V(k+1)%scal(one_csp / H(k+1, k))

                !-----------------------------------------
                !-----     Least-Squares Problem     -----
                !-----------------------------------------
                !> Apply Givens rotations to the Hessenberg matrix.
                call apply_givens_rotation(H(:k+1, k), c(:k), s(:k))
                !> Update the right-hand side vector accordingly.
                e(k+1) = -s(k)*e(k) ; e(k) = c(k)*e(k)
                !> Least-squares residual.
                beta = abs(e(k+1))

                ! Save metadata.
                gmres_meta%n_iter  = gmres_meta%n_iter + 1
                gmres_meta%n_inner = gmres_meta%n_inner + 1
                gmres_meta%res     = [ gmres_meta%res, abs(beta) ]

                ! Check convergence.
                write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k)   inner step ', k, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
                call log_information(msg, this_module, this_procedure)

                if (abs(beta) < tol) gmres_meta%converged = .true.
                if (gmres_meta%converged) exit gmres_iter
            enddo gmres_iter

            ! Update solution.
            k = min(k, kdim)
            y(1:k, 1:1) => e(:k) ; call trtrs("u", "n", "n", k, 1, H(:k, :k), k, y, k, info)
            ! dx = V e, computed in the (idle) work vector to avoid an allocation per restart.
            call linear_combination(wrk, V(:k), e(:k))
            if (ifprecond) call preconditioner%apply(wrk)
            call x%add(wrk)

            ! Recompute residual for sanity check.
            if (trans) then
                call A%apply_rmatvec(x, V(1))
            else
                call A%apply_matvec(x, V(1))
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()

            ! Initialize new starting Krylov vector if needed.
            beta = V(1)%norm()
            if (abs(beta) > 0.0_sp) call V(1)%scal(one_csp / beta)

            ! Save metadata.
            gmres_meta%n_iter  = gmres_meta%n_iter + 1
            gmres_meta%n_outer = gmres_meta%n_outer + 1
            gmres_meta%res = [ gmres_meta%res, abs(beta) ]

            write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k) outer step   ', gmres_meta%n_outer, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
            call log_information(msg, this_module, this_procedure)

            ! Exit gmres if desired accuracy is reached.
            if (abs(beta) < tol) then
               gmres_meta%converged = .true.
               exit
            end if
        enddo
        end associate

        ! Returns the number of iterations if converged
        if (gmres_meta%converged) then
            info = gmres_meta%n_iter
        else
            info = -gmres_meta%n_iter
        end if
        gmres_meta%info = info

        if (opts%if_print_metadata) call gmres_meta%print()

        ! Set metadata output
        if (present(meta)) then
            select type(meta)
            type is (gmres_sp_metadata)
                meta = gmres_meta
            class default
                call type_error('meta','gmres_sp_metadata','OUT',this_module,this_procedure)
            end select
        end if

        ! Cleanup (a caller-provided workspace is never freed here).
        if (.not. present(work)) call free_basis(wloc)
        nullify(wrk, V)

        call A%reset_counter(trans, 'gmres%post')
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure gmres_csp

    module procedure gmres_cdp
       ! Options.
        integer :: kdim, maxiter
        real(dp) :: tol, rtol_, atol_
        logical :: trans
        type(gmres_dp_opts)     :: opts
        type(gmres_dp_metadata) :: gmres_meta

        ! Workspace: work vector and Krylov subspace (pointers into `work` or into `wloc`).
        class(abstract_vector_cdp), allocatable, target :: wloc(:)
        class(abstract_vector_cdp), pointer :: wrk, V(:)
        integer :: nwork
        ! Hessenberg matrix.
        complex(dp), allocatable :: H(:, :)
        ! Least-squares variables.
        complex(dp), target, allocatable :: e(:)
        complex(dp), pointer :: y(:, :)
        real(dp) :: beta
        ! Givens rotations.
        complex(dp), allocatable :: c(:), s(:)

        ! Miscellaneous.
        character(len=*), parameter :: this_procedure = 'gmres_cdp'
        integer :: k, iostat
        character(len=256) :: msg

        if (time_lightkrylov()) call timer%start(this_procedure)
        ! Deals with the optional args.
        rtol_ = optval(rtol, rtol_dp)
        atol_ = optval(atol, atol_dp)
        if (present(options)) then
            select type (options)
            type is (gmres_dp_opts)
                opts = options
            class default
                call type_error('options','gmres_dp_opts','IN',this_module,this_procedure)
            end select
        else
            opts = gmres_dp_opts()
        endif

        kdim  = opts%kdim ; maxiter = opts%maxiter
        tol   = atol_ + rtol_ * b%norm()
        trans = optval(transpose, .false.)

        ! Workspace: user-provided, or allocated here and released at exit.
        nwork = gmres_work_size(kdim)
        if (present(work)) then
            call prepare_workspace(work, nwork, b, this_module, this_procedure)
            wrk => work(1) ; V => work(2:nwork)
        else
            allocate(wloc(nwork), mold=b, stat=iostat, errmsg=msg)
            call check_allocation(iostat, msg, this_module, this_procedure)
            call init_like_basis(wloc, b)
            wrk => wloc(1) ; V => wloc(2:nwork)
        endif
        call wrk%zero()
        call zero_basis(V)
        allocate(H(kdim+1, kdim), source=zero_cdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(e(kdim+1), source=zero_cdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(c(kdim), source=zero_cdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)
        allocate(s(kdim), source=zero_cdp, stat=iostat, errmsg=msg)
        call check_allocation(iostat, msg, this_module, this_procedure)

        ! Initialize metadata and & reset matvec counter
        gmres_meta = gmres_dp_metadata() ; gmres_meta%converged = .false.
        call A%reset_counter(trans, 'gmres%init')

        info = 0
        associate(ifprecond => present(preconditioner))
        do while ((.not. gmres_meta%converged) .and. (gmres_meta%n_outer <= maxiter))
            !> Initialize data
            H = 0.0_dp ; call zero_basis(V)
            if (x%norm() /= 0.0_dp) then
                if (trans) then
                    call A%apply_rmatvec(x, V(1))
                else
                    call A%apply_matvec(x, V(1))
                endif
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()
            e = 0.0_dp ; beta = V(1)%norm() ; e(1) = beta
            call V(1)%scal(one_cdp/beta)
            c = 0.0_dp ; s = 0.0_dp
            if (gmres_meta%n_outer == 0) then
               allocate(gmres_meta%res(1), source=abs(beta), stat=iostat, errmsg=msg)
               call check_allocation(iostat, msg, this_module, this_procedure)
               write(msg,'(2(A,ES11.4))') 'GMRES(k)   init step     : |res|= ', &
                        & abs(beta), ', tol= ', tol
               call log_information(msg, this_module, this_procedure)
            end if

            gmres_iter: do k = 1, kdim
                !> Preconditioner.
                call copy(wrk, V(k)) ; if (ifprecond) call preconditioner%apply(wrk, k, beta, tol)

                !-----------------------------------------
                !-----     Arnoldi factorization     -----
                !-----------------------------------------
                !> Matrix vector product.
                if (trans) then
                    call A%apply_rmatvec(wrk, V(k+1))
                else
                    call A%apply_matvec(wrk, V(k+1))
                endif
                !> Orthogonalization + Hessenberg update.
                call double_gram_schmidt_step(V(k+1), V(:k), info, &
                                              if_chk_orthonormal=.false., beta=H(:k, k))
                call check_info(info, 'double_gram_schmidt_step', this_module, this_procedure)
                !> Update Hessenberg matrix and normalize residual Krylov vector.
                H(k+1, k) = V(k+1)%norm()
                if (abs(H(k+1, k)) > tol) call V(k+1)%scal(one_cdp / H(k+1, k))

                !-----------------------------------------
                !-----     Least-Squares Problem     -----
                !-----------------------------------------
                !> Apply Givens rotations to the Hessenberg matrix.
                call apply_givens_rotation(H(:k+1, k), c(:k), s(:k))
                !> Update the right-hand side vector accordingly.
                e(k+1) = -s(k)*e(k) ; e(k) = c(k)*e(k)
                !> Least-squares residual.
                beta = abs(e(k+1))

                ! Save metadata.
                gmres_meta%n_iter  = gmres_meta%n_iter + 1
                gmres_meta%n_inner = gmres_meta%n_inner + 1
                gmres_meta%res     = [ gmres_meta%res, abs(beta) ]

                ! Check convergence.
                write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k)   inner step ', k, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
                call log_information(msg, this_module, this_procedure)

                if (abs(beta) < tol) gmres_meta%converged = .true.
                if (gmres_meta%converged) exit gmres_iter
            enddo gmres_iter

            ! Update solution.
            k = min(k, kdim)
            y(1:k, 1:1) => e(:k) ; call trtrs("u", "n", "n", k, 1, H(:k, :k), k, y, k, info)
            ! dx = V e, computed in the (idle) work vector to avoid an allocation per restart.
            call linear_combination(wrk, V(:k), e(:k))
            if (ifprecond) call preconditioner%apply(wrk)
            call x%add(wrk)

            ! Recompute residual for sanity check.
            if (trans) then
                call A%apply_rmatvec(x, V(1))
            else
                call A%apply_matvec(x, V(1))
            endif
            call V(1)%sub(b) ; call V(1)%chsgn()

            ! Initialize new starting Krylov vector if needed.
            beta = V(1)%norm()
            if (abs(beta) > 0.0_dp) call V(1)%scal(one_cdp / beta)

            ! Save metadata.
            gmres_meta%n_iter  = gmres_meta%n_iter + 1
            gmres_meta%n_outer = gmres_meta%n_outer + 1
            gmres_meta%res = [ gmres_meta%res, abs(beta) ]

            write(msg,'(A,I3,2(A,ES11.4))') 'GMRES(k) outer step   ', gmres_meta%n_outer, ': |res|= ', &
                            & abs(beta), ', tol= ', tol
            call log_information(msg, this_module, this_procedure)

            ! Exit gmres if desired accuracy is reached.
            if (abs(beta) < tol) then
               gmres_meta%converged = .true.
               exit
            end if
        enddo
        end associate

        ! Returns the number of iterations if converged
        if (gmres_meta%converged) then
            info = gmres_meta%n_iter
        else
            info = -gmres_meta%n_iter
        end if
        gmres_meta%info = info

        if (opts%if_print_metadata) call gmres_meta%print()

        ! Set metadata output
        if (present(meta)) then
            select type(meta)
            type is (gmres_dp_metadata)
                meta = gmres_meta
            class default
                call type_error('meta','gmres_dp_metadata','OUT',this_module,this_procedure)
            end select
        end if

        ! Cleanup (a caller-provided workspace is never freed here).
        if (.not. present(work)) call free_basis(wloc)
        nullify(wrk, V)

        call A%reset_counter(trans, 'gmres%post')
        if (time_lightkrylov()) call timer%stop(this_procedure)
    end procedure gmres_cdp


    module procedure dense_gmres_rsp
    type(dense_vector_rsp) :: b_, x_
    type(dense_linop_rsp)  :: A_
    ! Wrap data into convenience types.
    A_ = dense_linop(A)
    b_ = dense_vector(b)
    x_ = dense_vector(x)
    ! Call abstract gmres.
    call gmres(A_, b_, x_, info, rtol, atol, preconditioner, options, transpose, meta)
    ! Extract solution.
    x = x_%data
    end procedure dense_gmres_rsp
    module procedure dense_gmres_rdp
    type(dense_vector_rdp) :: b_, x_
    type(dense_linop_rdp)  :: A_
    ! Wrap data into convenience types.
    A_ = dense_linop(A)
    b_ = dense_vector(b)
    x_ = dense_vector(x)
    ! Call abstract gmres.
    call gmres(A_, b_, x_, info, rtol, atol, preconditioner, options, transpose, meta)
    ! Extract solution.
    x = x_%data
    end procedure dense_gmres_rdp
    module procedure dense_gmres_csp
    type(dense_vector_csp) :: b_, x_
    type(dense_linop_csp)  :: A_
    ! Wrap data into convenience types.
    A_ = dense_linop(A)
    b_ = dense_vector(b)
    x_ = dense_vector(x)
    ! Call abstract gmres.
    call gmres(A_, b_, x_, info, rtol, atol, preconditioner, options, transpose, meta)
    ! Extract solution.
    x = x_%data
    end procedure dense_gmres_csp
    module procedure dense_gmres_cdp
    type(dense_vector_cdp) :: b_, x_
    type(dense_linop_cdp)  :: A_
    ! Wrap data into convenience types.
    A_ = dense_linop(A)
    b_ = dense_vector(b)
    x_ = dense_vector(x)
    ! Call abstract gmres.
    call gmres(A_, b_, x_, info, rtol, atol, preconditioner, options, transpose, meta)
    ! Extract solution.
    x = x_%data
    end procedure dense_gmres_cdp
end submodule gmres_solver