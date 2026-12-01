module LightKrylov_BaseKrylov
    !!  This module provides a collection of Krylov-based factorizations forming the
    !!  computational core of `LightKrylov`. It also provides a set of utility functions
    !!  to operate on arrays of `abstract_vector`. The most important ones are:
    !!
    !!  - `arnoldi(A, X, H, info)`: Arnoldi factorization for general square matrices.
    !!  - `lanczos(A, X, H, info)`: Lanczos factorization for general symmetric/hermitian matrices.
    !!  - `bidiagonalization(A, U, V, B)`: Lanczos bidiagonalization for arbitrary matrices.
    !!  - `qr(X, R, perm, info)`: QR factorization (with and without column pivoting) of an array
    !!    of `abstract_vector`.


    !--------------------------------------------
    !-----     Standard Fortran Library     -----
    !--------------------------------------------
    use stdlib_optval, only: optval
    use stdlib_linalg, only: eye, schur, norm, mnorm, svd, diag, hermitian

    !-------------------------------
    !-----     LightKrylov     -----
    !-------------------------------
    use LightKrylov_Constants
    use LightKrylov_Logger, only: log_information, stop_error, check_info
    use LightKrylov_Timing, only: timer => global_lightkrylov_timer, time_lightkrylov
    use LightKrylov_AbstractVectors
    use LightKrylov_AbstractLinops
    use LightKrylov_Utils

    implicit none(type, external)
    private

    character(len=*), parameter :: this_module      = 'LK_BKrylov'
    character(len=*), parameter :: this_module_long = 'LightKrylov_BaseKrylov'

    !----- Krylov processes ------
    public :: arnoldi
    public :: bidiagonalization
    public :: lanczos
    public :: ssy

    !----- Utility functions ------
    public :: qr
    public :: double_gram_schmidt_step
    public :: is_orthonormal
    public :: orthonormalize_basis
    public :: orthogonalize_against_basis
    public :: biorthonormalize_bases
    public :: permcols, invperm

    public :: initialize_krylov_subspace
    public :: initialize_random_orthonormal_basis
    public :: krylov_schur
    public :: krylov_schur_work_size, biorthonormalize_work_size

    !------------------------------------
    !-----                          -----
    !-----     KRYLOV PROCESSES     -----
    !-----                          -----
    !------------------------------------

    interface arnoldi
        !!  ### Description
        !!
        !!  Given a square linear operator \( A \), find matrices \( X \) and \( H \) such that
        !!
        !!  \[
        !!      A X_k = X_k H_k + H_{k+1,k} X_{k+1} E_k^T,
        !!  \]
        !!
        !!  where \( X \) is an orthogonal basis, \( H \) is upper Hessenberg, and for
        !!  block Arnoldi with block size \( p \), \( H_{k+1,k} \) is a \( p \times p \)
        !!  matrix (reducing to a scalar \( h_{k+1,k} \) when \( p = 1 \)).
        !!
        !!  **Algorithmic Features**
        !!
        !!  - The operator \( A \) only needs to be accessed through matrix-vector products.
        !!  - Constructs an orthonormal Krylov basis \( X \) via the Gram-Schmidt process.
        !!  - Constructs an upper Hessenberg matrix \( H \) whose eigenvalues approximates those of \( A \).
        !!  - Checks for convergence and invariant subspaces.
        !   - Block version available (experimental).
        !!
        !!  **References**
        !!
        !!  - Y. Saad. "Iterative methods for sparse linear systems", SIAM 2nd edition, 2003.
        !!    see Chapter 6.3: Arnoldi's method.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call arnoldi(A, X, H, info [, kstart] [, kend] [, tol] [, transpose] [, blksize])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `A` : Linear operator derived from one the base types provided by the `AbstractLinops`
        !!          module. The operator needs to be square, i.e. the dimension of its domain and
        !!          co-domain is the same. It is an `intent(inout)` argument.
        !!
        !!  - `X` : Array of types derived from one the base types provided by the `AbstractVectors`
        !!          module. It needs to be consistent with the type of `A`. On exit, it contains the
        !!          the computed Krylov vectors. The first entry `X(1)` is the starting vector for
        !!          the Arnoldi factorization. Additionally, the maximum number of Arnoldi steps
        !!          is equal to `size(X) - 1`. It is an `intent(inout)` argument.
        !!
        !!  -`H` : `real` or `complex` rank-2 array. On exit, it contains the
        !!          \( (k_{max} \times p + p) \times (k_{max} \times p) \) upper Hessenberg matrix
        !!          computed from the Arnoldi factorization, where \( k_{max} = size(X)/p - 1 \) is the
        !!          maximum number of Arnoldi steps and \( p \) is the block size (default 1).
        !!          It is an `intent(inout)` argument.
        !!
        !!  -`info` :   `integer` variable. It is the `LightKrylov` information flag. On exit, if
        !!              `info` > 0, the Arnoldi factorization experienced a lucky breakdown.
        !!              The array of Krylov vectors `X` spans an \(A\)-invariant subpsace of
        !!              dimension `info`. If `info` < 0, an input argument is illegal:
        !!              `info = -3` indicates that `H` is not large enough: it must have
        !!              leading dimensions at least `(size(X), p*kdim)` with
        !!              `kdim = (size(X) - p) / p` and block size `p`;
        !!              `info = -5` indicates an illegal `kstart`; `info = -6` an illegal `kend`;
        !!              `info = -7` a negative tolerance; `info = -9` an illegal `blksize`
        !!              (`blksize` \(\leq\) 0 or `size(X)` not divisible by `blksize`).
        !!
        !!  - `kstart` (*optional*) :   `integer` value determining the index of the first Arnoldi
        !!                              step to be computed. By default, `kstart = 1`. It is an
        !!                              optional `intent(in)` argument.
        !!
        !!  - `kend` (*optional*)   :   `integer` value determining the index of the last Arnoldi step
        !!                              to be computed. It is an optional `intent(in)` argument.
        !!                              By default, `kend = size(X) - 1`.
        !!
        !!  - `tol` (*optional*)    :   Numerical tolerance below which a subspace is considered
        !!                              to be \( A \)-invariant. It is an optional `intent(in)` argument.
        !!                              By default `tol = atol_sp` or `tol = atol_rp` depending on the
        !!                              kind of `A`.
        !!
        !!  - `transpose` (*optional*)  :   `logical` flag determining whether the Arnoldi factorization
        !!                                  is applied to \( A \) or \( A^H \). It is an optional `intent(in)`
        !!                                  argument. Default `transpose = .false.`
        !!
        !!  - `blksize` (*optional*)    :   `integer` value determining the dimension of a block for the
        !!                                  block Arnoldi factorization. It is an optional `intent(in)`
        !!                                  argument. Default is `blksize=1`. The block size \( p \) must divide
        !!                                  `size(X)` evenly, and the maximum number of Arnoldi steps is
        !!                                  \( k_{max} = (size(X) - p) / p \).
        module subroutine arnoldi_rsp(A, X, H, info, kstart, kend, tol, transpose, blksize)
            implicit none(type, external)
            class(abstract_linop_rsp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_rsp), intent(inout) :: X(:)
            !! Orthogonal basis for the generated Krylov subspace.
            real(sp), intent(inout) :: H(:, :)
            !! Upper Hessenberg matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Arnoldi factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Arnoldi factorization (default `size(X)-1`)
            logical, optional, intent(in) :: transpose
            !! Whether \( \mathbf{A} \) is being transposed or not (default `.false.`)
            real(sp), optional, intent(in) :: tol
            !! Tolerance to determine whether an invariant subspace has been computed or not.
            integer, optional, intent(in) :: blksize
            !! Block size for block Arnoldi (default 1).
        end subroutine arnoldi_rsp

        module subroutine arnoldi_rdp(A, X, H, info, kstart, kend, tol, transpose, blksize)
            implicit none(type, external)
            class(abstract_linop_rdp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_rdp), intent(inout) :: X(:)
            !! Orthogonal basis for the generated Krylov subspace.
            real(dp), intent(inout) :: H(:, :)
            !! Upper Hessenberg matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Arnoldi factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Arnoldi factorization (default `size(X)-1`)
            logical, optional, intent(in) :: transpose
            !! Whether \( \mathbf{A} \) is being transposed or not (default `.false.`)
            real(dp), optional, intent(in) :: tol
            !! Tolerance to determine whether an invariant subspace has been computed or not.
            integer, optional, intent(in) :: blksize
            !! Block size for block Arnoldi (default 1).
        end subroutine arnoldi_rdp

        module subroutine arnoldi_csp(A, X, H, info, kstart, kend, tol, transpose, blksize)
            implicit none(type, external)
            class(abstract_linop_csp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_csp), intent(inout) :: X(:)
            !! Orthogonal basis for the generated Krylov subspace.
            complex(sp), intent(inout) :: H(:, :)
            !! Upper Hessenberg matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Arnoldi factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Arnoldi factorization (default `size(X)-1`)
            logical, optional, intent(in) :: transpose
            !! Whether \( \mathbf{A} \) is being transposed or not (default `.false.`)
            real(sp), optional, intent(in) :: tol
            !! Tolerance to determine whether an invariant subspace has been computed or not.
            integer, optional, intent(in) :: blksize
            !! Block size for block Arnoldi (default 1).
        end subroutine arnoldi_csp

        module subroutine arnoldi_cdp(A, X, H, info, kstart, kend, tol, transpose, blksize)
            implicit none(type, external)
            class(abstract_linop_cdp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_cdp), intent(inout) :: X(:)
            !! Orthogonal basis for the generated Krylov subspace.
            complex(dp), intent(inout) :: H(:, :)
            !! Upper Hessenberg matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Arnoldi factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Arnoldi factorization (default `size(X)-1`)
            logical, optional, intent(in) :: transpose
            !! Whether \( \mathbf{A} \) is being transposed or not (default `.false.`)
            real(dp), optional, intent(in) :: tol
            !! Tolerance to determine whether an invariant subspace has been computed or not.
            integer, optional, intent(in) :: blksize
            !! Block size for block Arnoldi (default 1).
        end subroutine arnoldi_cdp

    end interface

    interface lanczos
        !!  ### Description
        !!
        !!  Given a symmetric or Hermitian linear operator \( A \), find matrices \( X \) and
        !!  \( T \) such that
        !!
        !!  \[
        !!      AX_k = X_k T_k + t_{k+1, k} x_{k+1} e_k^T,
        !!  \]
        !!
        !!  where \( X \) is an orthogonal basis and \( T \) is symmetric tridiagonal.
        !!
        !!  **Algorithmic Features**
        !!
        !!  - The operator \( A \) only needs to be accessed through matrix-vector products.
        !!  - Constructs an orthonormal Krylov basis \( X \) via the Lanczos process with full
        !!    reorthogonalization.
        !!  - Constructs a symmetric tridiagonal matrix \( T \) whose eigenvalues approximates those of \( A \).
        !!  - Checks for convergence and invariant subspaces.
        !!
        !!  **References**
        !!
        !!  - Y. Saad. "Iterative methods for sparse linear systems", SIAM 2nd edition, 2003.
        !!    see Chapter 6.6: The symmetric Lanczos algorithm.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call lanczos(A, X, T, info [, kstart] [, kend] [, tol])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `A`   :   Symmetric or Hermitian linear operator derived from one the base types
        !!              provided by the `AbstractLinops` module. It is an `intent(inout)` argument.
        !!
        !!  - `X`   :   Array of types derived from one the base types provided by the `AbstractVectors`
        !!              module. It needs to be consistent with the type of `A`. On exit, it contains the
        !!              the computed Krylov vectors. The first entry `X(1)` is the starting vector for
        !!              the Lanczos factorization. Additionally, the maximum number of Lanczos steps
        !!              is equal to `size(X) - 1`. It is an `intent(inout)` argument.
        !!
        !!  - `T`   :   `real` or `complex` rank-2 array. On exit, it contains the \( (k+1) \times k\)
        !!              symmetric tridiagonal matrix computed from the Arnoldi factorization. It is an
        !!              `intent(inout)` argument.
        !!
        !!  - `info`    :   `integer` variable. It is the `LightKrylov` information flag. On exit, if
        !!                  `info` > 0, the Lanczos factorization experienced a lucky breakdown.
        !!                  The array of Krylov vectors `X` spans an \(A\)-invariant subpsace of
        !!                  dimension `info`.
        !!
        !!  - `kstart` (*optional*) :   `integer` value determining the index of the first Lanczos
        !!                              step to be computed. It is an optional `intent(in)` argument.
        !!                              By default, `kstart = 1`.
        !!
        !!  - `kend` (*optional*)   :   `integer` value determining the index of the last Lanczos step
        !!                              to be computed. It is an optional `intent(in)` argument.
        !!                              By default, `kend = size(X) - 1`.
        !!
        !!  - `tol` (*optional*)    :   Numerical tolerance below which a subspace is considered
        !!                              to be \( A \)-invariant. It is an optional `intent(in)` argument.
        !!                              By default `tol = atol_sp` or `tol = atol_rp` depending on the
        !!                              kind of `A`.
        module subroutine lanczos_tridiagonalization_rsp(A, X, T, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_sym_linop_rsp), intent(inout) :: A
            class(abstract_vector_rsp), intent(inout) :: X(:)
            real(sp), intent(inout) :: T(:, :)
            integer, intent(out) :: info
            integer, optional, intent(in) :: kstart
            integer, optional, intent(in) :: kend
            real(sp), optional, intent(in) :: tol
        end subroutine lanczos_tridiagonalization_rsp

        module subroutine lanczos_tridiagonalization_rdp(A, X, T, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_sym_linop_rdp), intent(inout) :: A
            class(abstract_vector_rdp), intent(inout) :: X(:)
            real(dp), intent(inout) :: T(:, :)
            integer, intent(out) :: info
            integer, optional, intent(in) :: kstart
            integer, optional, intent(in) :: kend
            real(dp), optional, intent(in) :: tol
        end subroutine lanczos_tridiagonalization_rdp

        module subroutine lanczos_tridiagonalization_csp(A, X, T, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_hermitian_linop_csp), intent(inout) :: A
            class(abstract_vector_csp), intent(inout) :: X(:)
            complex(sp), intent(inout) :: T(:, :)
            integer, intent(out) :: info
            integer, optional, intent(in) :: kstart
            integer, optional, intent(in) :: kend
            real(sp), optional, intent(in) :: tol
        end subroutine lanczos_tridiagonalization_csp

        module subroutine lanczos_tridiagonalization_cdp(A, X, T, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_hermitian_linop_cdp), intent(inout) :: A
            class(abstract_vector_cdp), intent(inout) :: X(:)
            complex(dp), intent(inout) :: T(:, :)
            integer, intent(out) :: info
            integer, optional, intent(in) :: kstart
            integer, optional, intent(in) :: kend
            real(dp), optional, intent(in) :: tol
        end subroutine lanczos_tridiagonalization_cdp

    end interface

    interface bidiagonalization
        !!  ### Description
        !!
        !!  Given a general linear operator \( A \), find matrices \( U \), \( V \) and
        !!  \( B \) such that
        !!
        !!  \[
        !!      \begin{aligned}
        !!          AV_k & = U_k T_k + t_{k+1, k} v_{k+1} e_k^T, \\
        !!          A^H U_k & = V_k T_k^T + t_{k+1, k} u_{k+1} e_k^T
        !!      \end{aligned}
        !!  \]
        !!
        !!  where \( U \) and \( V \) are orthogonal bases for the column span and row span
        !!  of \( A \), respectively, and \( B \) is a bidiagonal matrix.
        !!
        !!  **Algorithmic Features**
        !!
        !!  - The operator \( A \) only needs to be accessed through matrix-vector products.
        !!  - Constructs an orthonormal Krylov basis \( U \) for the column span of \( A \).
        !!  - Constructs an orthonormal Krylov basis \( V \) for the row span of \( A \).
        !!  - Constructs a bidiagonal matrix \( B \) whose singular values approximates those of \( A \).
        !!  - Checks for convergence and invariant subspaces.
        !!
        !!  **References**
        !!
        !!  - R. M. Larsen. "Lanczos bidiagonalization with partial reorthogonalization."
        !!    Technical Report, 1998. [(PDF)](http://sun.stanford.edu/~rmunk/PROPACK/paper.pdf)
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call bidiagonalization(A, U, V, B, info [, kstart] [, kend] [, tol])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `A`   :   Linear operator derived from one the base types provided by the
        !!              `AbstractLinops` module. It is an `intent(inout)` argument.
        !!
        !!  - `U`   :   Array of types derived from one the base types provided by the `AbstractVectors`
        !!              module. It needs to be consistent with the type of `A`. On exit, it contains the
        !!              the computed Krylov vectors for the column span of `A`. The first entry `U(1)`
        !!              is the starting vector for the Lanczos factorization. Additionally, the
        !!              maximum number of Lanczos steps is equal to `size(X) - 1`.
        !!              It is an `intent(inout)` argument.
        !!
        !!  - `V`   :   Array of types derived from one the base types provided by the `AbstractVectors`
        !!              module. It needs to be consistent with the type of `A`. On exit, it contains the
        !!              the computed Krylov vectors for the row span of `A`. It is an `intent(inout)`
        !!              argument.
        !!
        !!  - `B`   :   `real` or `complex` rank-2 array. On exit, it contains the \( (k+1) \times k\)
        !!              bidiagonal matrix computed from the Lanczos factorization. It is an `intent(inout)`
        !!              argument.
        !!
        !!  - `info`    :   `integer` variable. It is the `LightKrylov` information flag. On exit, if
        !!                  `info` > 0, the Lanczos factorization experienced a lucky breakdown.
        !!
        !!  - `kstart` (*optional*) :   `integer` value determining the index of the first Lanczos
        !!                              step to be computed. It is an optional `intent(in)` argument.
        !!                              By default, `kstart = 1`.
        !!
        !!  - `kend` (*optional*)   :   `integer` value determining the index of the last Lanczos step
        !!                              to be computed. It is an optional `intent(in)` argument.
        !!                              By default, `kend = size(X) - 1`.
        !!
        !!  - `tol` (*optional*)    :   Numerical tolerance below which a subspace is considered
        !!                              to be \( A \)-invariant. It is an optional `intent(in)` argument.
        !!                              By default `tol = atol_sp` or `tol = atol_rp` depending on the
        !!                              kind of `A`.
        module subroutine lanczos_bidiagonalization_rsp(A, U, V, B, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_linop_rsp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_rsp), intent(inout) :: U(:)
            !! Orthonormal basis for the column span of \(\mathbf{A}\). On entry, `U(1)` needs to
            !! be set to the starting Krylov vector.
            class(abstract_vector_rsp), intent(inout) :: V(:)
            !! Orthonormal basis for the row span of \(\mathbf{A}\).
            real(sp), intent(inout) :: B(:, :)
            !! Bidiagonal matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Lanczos factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Lanczos factorization (default size(U) - 1).
            real(sp), optional, intent(in) :: tol
            !! Tolerance to determine whether invariant subspaces have been computed or not.
        end subroutine lanczos_bidiagonalization_rsp

        module subroutine lanczos_bidiagonalization_rdp(A, U, V, B, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_linop_rdp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_rdp), intent(inout) :: U(:)
            !! Orthonormal basis for the column span of \(\mathbf{A}\). On entry, `U(1)` needs to
            !! be set to the starting Krylov vector.
            class(abstract_vector_rdp), intent(inout) :: V(:)
            !! Orthonormal basis for the row span of \(\mathbf{A}\).
            real(dp), intent(inout) :: B(:, :)
            !! Bidiagonal matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Lanczos factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Lanczos factorization (default size(U) - 1).
            real(dp), optional, intent(in) :: tol
            !! Tolerance to determine whether invariant subspaces have been computed or not.
        end subroutine lanczos_bidiagonalization_rdp

        module subroutine lanczos_bidiagonalization_csp(A, U, V, B, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_linop_csp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_csp), intent(inout) :: U(:)
            !! Orthonormal basis for the column span of \(\mathbf{A}\). On entry, `U(1)` needs to
            !! be set to the starting Krylov vector.
            class(abstract_vector_csp), intent(inout) :: V(:)
            !! Orthonormal basis for the row span of \(\mathbf{A}\).
            complex(sp), intent(inout) :: B(:, :)
            !! Bidiagonal matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Lanczos factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Lanczos factorization (default size(U) - 1).
            real(sp), optional, intent(in) :: tol
            !! Tolerance to determine whether invariant subspaces have been computed or not.
        end subroutine lanczos_bidiagonalization_csp

        module subroutine lanczos_bidiagonalization_cdp(A, U, V, B, info, kstart, kend, tol)
            implicit none(type, external)
            class(abstract_linop_cdp), intent(inout) :: A
            !! Linear operator to be factorized.
            class(abstract_vector_cdp), intent(inout) :: U(:)
            !! Orthonormal basis for the column span of \(\mathbf{A}\). On entry, `U(1)` needs to
            !! be set to the starting Krylov vector.
            class(abstract_vector_cdp), intent(inout) :: V(:)
            !! Orthonormal basis for the row span of \(\mathbf{A}\).
            complex(dp), intent(inout) :: B(:, :)
            !! Bidiagonal matrix.
            integer, intent(out) :: info
            !! Information flag.
            integer, optional, intent(in) :: kstart
            !! Starting index for the Lanczos factorization (default 1).
            integer, optional, intent(in) :: kend
            !! Final index for the Lanczos factorization (default size(U) - 1).
            real(dp), optional, intent(in) :: tol
            !! Tolerance to determine whether invariant subspaces have been computed or not.
        end subroutine lanczos_bidiagonalization_cdp

    end interface


    interface ssy
        !! ### Description
        !!
        !!  Given a linear operator \( A \) with full column rank and the associated saddle-point problem
        !!
        !!  \[
        !!      \begin{bmatrix}
        !!          I & A \\
        !!          A^\top &
        !!      \end{bmatrix}
        !!      \begin{bmatrix}
        !!          x \\ y
        !!      \end{bmatrix}
        !!      =
        !!      \begin{bmatrix}
        !!          b \\ c
        !!      \end{bmatrix},
        !!  \]
        !!
        !!  the Saunders-Simon-Yip factorization computes orthonormal bases \( U \) and \( V \) for the column-span
        !!  and of \( AA^\top \) and \( A^\top A \), respectively, and a tridiagonal matrix \( T \) such that
        !!
        !!  \[
        !!      U^\top A V = T.
        !!  \]
        !!
        !!  with \( \beta u_1 = b \) and \( \gamma v_1 = c \).
        !!
        !!  **Algorithmic Features**
        !!
        !!  - The operator \(A\) only needs to be accessed through matrix-vector products.
        !!  - Constructs an orthonormal basis for the Krylov subspace \(\mathcal{K} = \left( b, AA^\top b, \cdots \right)\).
        !!  - Constructs an orthonormal basis for the Krylov subspace \(\mathcal{K} = \left( c, A^\top A c, \cdots, \right)\).
        !!  - Constructs a tridiagonal matrix \( T \) such that \( U^\top A V = T \).
        !!  - Checks for convergence and invariant subspaces.
        !!
        !!  **References**
        !!
        !!  - A. Buttari, D. Orban, D. Ruiz, and D. Titly-Peloquin. "A tridiagonalization method for
        !!   symmetric saddle-point systems". SIAM Journal on Scientific Computing, 41(5), 2019.
        !!  [(PDF)](https://hal.science/hal-02343661/file/A_Tridiagonalization_Method_for_Symmetric_Saddle_Point_and_Quasi_Definite_Systems_.pdf)
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call ssy(A, U, V, T, info [, kstart] [, kend] [, tol])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `A`   :   Linear operator derived from one the base types provided by the
        !!              `AbstractLinops` module. It is an `intent(inout)` argument.
        !!
        !!  - `U`   :   Arrays of types derived from one the base types provided by the `AbstractVectors`
        !!              module. It needs to be consistent with the type of `A`. On entry, `U(1) = b`.
        !!              On exit, it contains an orthonormal basis for \(\mathcal{K} = \left(b, A A^\top b, \cdots \right)\).
        !!              It is an `intent(inout)` argument.
        !!
        !!  - `V`   :   Arrays of types derived from one the base types provided by the `AbstractVectors`
        !!              module. It needs to be consistent with the type o f`A`. On entry, `V(1) = c`.
        !!              On exit, it contains an orthonormal basis for \(\mathcal{K} = \left(c, A^\top A c, \cdots \right)\).
        !!              It is an `intent(inout)` argument.
        !!
        !!  - `T`   :   `real` or `complex` rank-2 array. On exit, it contains the \((k+1) \times (k+1)\)
        !!              tridiagonal matrix computed from the SSY factorization. It is an `intent(inout)` argument.
        !!
        !!  - `info`    :   `integer` variable. It is the `LightKrylov` information flag. On exit, if `info > 0`
        !!                  the SSY process experienced a lucky breakdown.
        !!
        !!  - `kstart` (*optional*) :   `integer` value determining the index of the first SSY step to be
        !!                              computed. It is an optional `intent(in)` argument. By default, `kstart = 1`.
        !!
        !!  - `kend` (*optional*)   :   `integer` value determining the index of the last SSY step to be computed.
        !!                              It is an optional `intent(in)` argument. By default, `kend = size(U) - 1`.
        !!
        !!  - `tol` (*optional*)    :   Numerical tolerance below which a subspace is considered to be \(A\)-invariant.
        !!                              It is an optional `intent(in)` argument. By default `tol = atol_sp` or
        !!                              `tol = atol_dp` depending on the kind of `A`.
    module subroutine ssy_rsp(A, U, V, T, info, kstart, kend, tol)
        implicit none (type, external)
        class(abstract_linop_rsp), intent(inout) :: A
        !! Linear operator to be factorized.
        class(abstract_vector_rsp), intent(inout) :: U(:)
        !! Orthonormal basis for the span of \(AA^\top\). On entry, `U(1)` needs to
        !! be set to the starting Krylov vector b (non-normalized).
        class(abstract_vector_rsp), intent(inout) :: V(:)
        !! Orthonormal basis for the row span of \(A^\top A\). On entry, `V(1)` needs to
        !! be set to the starting Krylov vector c (non-normalized).
        real(sp), intent(inout) :: T(:, :)
        !! Tridiagonal matrix.
        integer, intent(out) :: info
        !! Information flag.
        integer, optional, intent(in) :: kstart
        !! Starting index for the SSY factorization (default 1)
        integer, optional, intent(in) :: kend
        !! Final index for the SSY factorization (default size(U)-1).
        real(sp), optional, intent(in) :: tol
        !! Tolerance to determine whether invariant subspaces have been computed or not.
    end subroutine ssy_rsp
    module subroutine ssy_rdp(A, U, V, T, info, kstart, kend, tol)
        implicit none (type, external)
        class(abstract_linop_rdp), intent(inout) :: A
        !! Linear operator to be factorized.
        class(abstract_vector_rdp), intent(inout) :: U(:)
        !! Orthonormal basis for the span of \(AA^\top\). On entry, `U(1)` needs to
        !! be set to the starting Krylov vector b (non-normalized).
        class(abstract_vector_rdp), intent(inout) :: V(:)
        !! Orthonormal basis for the row span of \(A^\top A\). On entry, `V(1)` needs to
        !! be set to the starting Krylov vector c (non-normalized).
        real(dp), intent(inout) :: T(:, :)
        !! Tridiagonal matrix.
        integer, intent(out) :: info
        !! Information flag.
        integer, optional, intent(in) :: kstart
        !! Starting index for the SSY factorization (default 1)
        integer, optional, intent(in) :: kend
        !! Final index for the SSY factorization (default size(U)-1).
        real(dp), optional, intent(in) :: tol
        !! Tolerance to determine whether invariant subspaces have been computed or not.
    end subroutine ssy_rdp
    module subroutine ssy_csp(A, U, V, T, info, kstart, kend, tol)
        implicit none (type, external)
        class(abstract_linop_csp), intent(inout) :: A
        !! Linear operator to be factorized.
        class(abstract_vector_csp), intent(inout) :: U(:)
        !! Orthonormal basis for the span of \(AA^\top\). On entry, `U(1)` needs to
        !! be set to the starting Krylov vector b (non-normalized).
        class(abstract_vector_csp), intent(inout) :: V(:)
        !! Orthonormal basis for the row span of \(A^\top A\). On entry, `V(1)` needs to
        !! be set to the starting Krylov vector c (non-normalized).
        complex(sp), intent(inout) :: T(:, :)
        !! Tridiagonal matrix.
        integer, intent(out) :: info
        !! Information flag.
        integer, optional, intent(in) :: kstart
        !! Starting index for the SSY factorization (default 1)
        integer, optional, intent(in) :: kend
        !! Final index for the SSY factorization (default size(U)-1).
        real(sp), optional, intent(in) :: tol
        !! Tolerance to determine whether invariant subspaces have been computed or not.
    end subroutine ssy_csp
    module subroutine ssy_cdp(A, U, V, T, info, kstart, kend, tol)
        implicit none (type, external)
        class(abstract_linop_cdp), intent(inout) :: A
        !! Linear operator to be factorized.
        class(abstract_vector_cdp), intent(inout) :: U(:)
        !! Orthonormal basis for the span of \(AA^\top\). On entry, `U(1)` needs to
        !! be set to the starting Krylov vector b (non-normalized).
        class(abstract_vector_cdp), intent(inout) :: V(:)
        !! Orthonormal basis for the row span of \(A^\top A\). On entry, `V(1)` needs to
        !! be set to the starting Krylov vector c (non-normalized).
        complex(dp), intent(inout) :: T(:, :)
        !! Tridiagonal matrix.
        integer, intent(out) :: info
        !! Information flag.
        integer, optional, intent(in) :: kstart
        !! Starting index for the SSY factorization (default 1)
        integer, optional, intent(in) :: kend
        !! Final index for the SSY factorization (default size(U)-1).
        real(dp), optional, intent(in) :: tol
        !! Tolerance to determine whether invariant subspaces have been computed or not.
    end subroutine ssy_cdp
    end interface

    !-------------------------------------
    !-----                           -----
    !-----     UTILITY FUNCTIONS     -----
    !-----                           -----
    !-------------------------------------

    interface qr
        !!  ### Description
        !!
        !!  Given an array \( X \) of types derived from `abstract_vector`, it computes the
        !!  *in-place* QR factorization of \( X \), i.e.
        !!
        !!  \[
        !!      X = QR,
        !!  \]
        !!
        !!  where \( Q \) is an orthonormal arrays of vectors such that \( Q^H Q = I \) and
        !!  \( R \) is upper triangular. Note that it can also perform the QR factorization
        !!  with column pivoting
        !!
        !!  \[
        !!      XP = QR
        !!  \]
        !!
        !!  where \( P \) is a permutation matrix ensuring that the diagonal entries of \( R \)
        !!  have non-increasing absolute values. This amounts to using the pivoting QR as a
        !!  rank-revealing factorization.
        !!
        !!  **References**
        !!
        !!  - G. H. Golub & C. F. Van Loan. "Matrix Computations". 4th edition, The John Hopkins
        !!   University Press, 2013.
        !!   See Chapter 5.2.8: Modified Gram-Schmidt algorithm.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call qr(Q [, R] [, perm], info [, tol])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `Q`   :   Array of types derived from one of the base types provided in the
        !!              `AbstractVectors` module. On entry, it contains the original array.
        !!              On exit, it is overwritten by the orthogonal basis for its span.
        !!              It is an `intent(inout)` argument.
        !!
        !!  - `R`   :   `real` or `complex` rank-2 array. On exit, its contains the upper triangular
        !!              matrix resulting from the QR factorization. It is an `intent(out)` argument.
        !!
        !!  - `perm` (*optional*)   :   Rank-1 array of `integer` corresponding to the indices of
        !!                              permuted columns. If `perm` is absent, the naive QR factorization
        !!                              is being computed. In is an optional `intent(in)` argument.
        !!
        !!  - `info`    :   `integer` information flag.
        !!
        !!  - `tol` (*optional*)    :   Numerical tolerance to determine whether two vectors are colinear
        !!                              or not. It is an optional `intent(in)` argument. Default `tol = atol_sp` or
        !!                              `tol = atol_dp`.
        module subroutine qr_no_pivoting_rsp(Q, R, info, tol)
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            real(sp), intent(out) :: R(:, :)
            !! Upper triangular matrix \(\mathbf{R}\) resulting from the QR factorization.
            integer, intent(out) :: info
            !! Information flag.
            real(sp), optional, intent(in) :: tol
        end subroutine qr_no_pivoting_rsp

        module subroutine qr_with_pivoting_rsp(Q, R, perm, info, tol)
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            real(sp), intent(out) :: R(:, :)
            !! Upper triangular matrix resulting from the QR factorization.
            integer, intent(out) :: perm(:)
            !! Permutation matrix.
            integer, intent(out) :: info
            !! Information flag.
            real(sp), optional, intent(in) :: tol
        end subroutine qr_with_pivoting_rsp

        module subroutine qr_no_pivoting_rdp(Q, R, info, tol)
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            real(dp), intent(out) :: R(:, :)
            !! Upper triangular matrix \(\mathbf{R}\) resulting from the QR factorization.
            integer, intent(out) :: info
            !! Information flag.
            real(dp), optional, intent(in) :: tol
        end subroutine qr_no_pivoting_rdp

        module subroutine qr_with_pivoting_rdp(Q, R, perm, info, tol)
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            real(dp), intent(out) :: R(:, :)
            !! Upper triangular matrix resulting from the QR factorization.
            integer, intent(out) :: perm(:)
            !! Permutation matrix.
            integer, intent(out) :: info
            !! Information flag.
            real(dp), optional, intent(in) :: tol
        end subroutine qr_with_pivoting_rdp

        module subroutine qr_no_pivoting_csp(Q, R, info, tol)
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            complex(sp), intent(out) :: R(:, :)
            !! Upper triangular matrix \(\mathbf{R}\) resulting from the QR factorization.
            integer, intent(out) :: info
            !! Information flag.
            real(sp), optional, intent(in) :: tol
        end subroutine qr_no_pivoting_csp

        module subroutine qr_with_pivoting_csp(Q, R, perm, info, tol)
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            complex(sp), intent(out) :: R(:, :)
            !! Upper triangular matrix resulting from the QR factorization.
            integer, intent(out) :: perm(:)
            !! Permutation matrix.
            integer, intent(out) :: info
            !! Information flag.
            real(sp), optional, intent(in) :: tol
        end subroutine qr_with_pivoting_csp

        module subroutine qr_no_pivoting_cdp(Q, R, info, tol)
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            complex(dp), intent(out) :: R(:, :)
            !! Upper triangular matrix \(\mathbf{R}\) resulting from the QR factorization.
            integer, intent(out) :: info
            !! Information flag.
            real(dp), optional, intent(in) :: tol
        end subroutine qr_no_pivoting_cdp

        module subroutine qr_with_pivoting_cdp(Q, R, perm, info, tol)
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: Q(:)
            !! Array of `abstract_vector` to be orthogonalized.
            complex(dp), intent(out) :: R(:, :)
            !! Upper triangular matrix resulting from the QR factorization.
            integer, intent(out) :: perm(:)
            !! Permutation matrix.
            integer, intent(out) :: info
            !! Information flag.
            real(dp), optional, intent(in) :: tol
        end subroutine qr_with_pivoting_cdp

    end interface

    interface permcols
        !!  ### Description
        !!
        !!  Given an array \( X \) and a permutation vector \( p \), this function computes
        !!  *in-place* the column-permuted matrix
        !!
        !!  \[
        !!      X = X P
        !!  \]
        !!
        !!  where \( P \) is the column-permutation matrix constructed from the permutation
        !!  vector \( p \).
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call permcols(X, perm)
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `X`   :   Array of vectors derived from the base types defined in the `AbstractVectors`
        !!              module. On entry, it is the original array. On exit, it contains the
        !!              column-permuted version computed in-place. It is an `intent(inout)` argument.
        !!
        !!  - `perm`    :   Rank-1 array of `integer` corresponding to the desired permutation vector.
        !!                  It is an `intent(in)` argument.
        module subroutine permcols_basis_rsp(Q, perm)
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: Q(:)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_basis_rsp

        module subroutine permcols_array_rsp(Q, perm)
            implicit none(type, external)
            real(sp), intent(inout) :: Q(:, :)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_array_rsp

        module subroutine permcols_basis_rdp(Q, perm)
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: Q(:)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_basis_rdp

        module subroutine permcols_array_rdp(Q, perm)
            implicit none(type, external)
            real(dp), intent(inout) :: Q(:, :)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_array_rdp

        module subroutine permcols_basis_csp(Q, perm)
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: Q(:)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_basis_csp

        module subroutine permcols_array_csp(Q, perm)
            implicit none(type, external)
            complex(sp), intent(inout) :: Q(:, :)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_array_csp

        module subroutine permcols_basis_cdp(Q, perm)
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: Q(:)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_basis_cdp

        module subroutine permcols_array_cdp(Q, perm)
            implicit none(type, external)
            complex(dp), intent(inout) :: Q(:, :)
            !! Basis vectors to be permuted.
            integer, intent(in) :: perm(:)
        end subroutine permcols_array_cdp

    end interface

    interface
        !!  ### Description
        !!
        !!  Given a permutation vector \( p \), this function computes the vector
        !!  representation of the inverse permutation matrix.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      inv_perm = invperm(perm)
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `perm`    :   Rank-1 array of `integer` corresponding to the desired permutation vector.
        !!                  It is an `intent(in)` argument.
        module function invperm(perm) result(inv_perm)
            implicit none(type, external)
            integer, intent(in) :: perm(:)
            integer, allocatable :: inv_perm(:)
        end function invperm
    end interface

    interface initialize_krylov_subspace
        !!  ### Description
        !!
        !!  Utility function to initialize a basis for a Krylov subspace.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call initialize_krylov_subspace(X [, X0])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `X`   :   Array of vectors that needs to be initialized. It is an `intent(inout)`
        !!              argument. Note that the first action in the subroutine is
        !!              `call zero_basis(X)`, effectively zeroing-out any data stored.
        !!
        !!  - `X0` (*optional*) :   Collection of vectors which will form the first few
        !!                          Krylov vectors. Note that `X0` need not be an orthonormal
        !!                          basis as this subroutine includes a `call orthonormalize_basis(X0)`.
        !!                          It is an optional `intent(in)` argument.
        module subroutine initialize_krylov_subspace_rsp(X, X0)
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: X(:)
            class(abstract_vector_rsp), optional, intent(in) :: X0(:)
        end subroutine initialize_krylov_subspace_rsp

        module subroutine initialize_krylov_subspace_rdp(X, X0)
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: X(:)
            class(abstract_vector_rdp), optional, intent(in) :: X0(:)
        end subroutine initialize_krylov_subspace_rdp

        module subroutine initialize_krylov_subspace_csp(X, X0)
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: X(:)
            class(abstract_vector_csp), optional, intent(in) :: X0(:)
        end subroutine initialize_krylov_subspace_csp

        module subroutine initialize_krylov_subspace_cdp(X, X0)
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: X(:)
            class(abstract_vector_cdp), optional, intent(in) :: X0(:)
        end subroutine initialize_krylov_subspace_cdp

    end interface

    interface initialize_random_orthonormal_basis
        !!  ### Description
        !!
        !!  Utility function to initialize a random orthonormal basis.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call initialize_random_orthonormal_basis(X)
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `X`   :   Array of vectors that needs to be initialized with random orthonormal vectors.
        !!              It is an `intent(inout)` argument.
        module subroutine initialize_random_orthonormal_basis_rsp(X)
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: X(:)
        end subroutine initialize_random_orthonormal_basis_rsp

        module subroutine initialize_random_orthonormal_basis_rdp(X)
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: X(:)
        end subroutine initialize_random_orthonormal_basis_rdp

        module subroutine initialize_random_orthonormal_basis_csp(X)
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: X(:)
        end subroutine initialize_random_orthonormal_basis_csp

        module subroutine initialize_random_orthonormal_basis_cdp(X)
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: X(:)
        end subroutine initialize_random_orthonormal_basis_cdp

    end interface

    interface is_orthonormal
        !!  ### Description
        !!
        !!  Utility function returning a logical `.true.` if the set of vectors stored in \( X \) form
        !!  an orthonormal set of vectors and `.false.` otherwise.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      out = is_orthonormal(X)
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `X`   :   Array of derived types extended from the base types provided in the
        !!              `AbstractVectors` module. It is an `intent(in)` argument.
        module function is_orthonormal_rsp(X) result(ortho)
            implicit none(type, external)
            class(abstract_vector_rsp), intent(in) :: X(:)
            logical :: ortho
        end function is_orthonormal_rsp

        module function is_orthonormal_rdp(X) result(ortho)
            implicit none(type, external)
            class(abstract_vector_rdp), intent(in) :: X(:)
            logical :: ortho
        end function is_orthonormal_rdp

        module function is_orthonormal_csp(X) result(ortho)
            implicit none(type, external)
            class(abstract_vector_csp), intent(in) :: X(:)
            logical :: ortho
        end function is_orthonormal_csp

        module function is_orthonormal_cdp(X) result(ortho)
            implicit none(type, external)
            class(abstract_vector_cdp), intent(in) :: X(:)
            logical :: ortho
        end function is_orthonormal_cdp

    end interface

    interface orthonormalize_basis
        !!  ### Description
        !!
        !!  Given an array \( X \) of vectors, it computes an orthonormal basis for its
        !!  column-span using the `double_gram_schmidt` process. All computations are done
        !!  in-place.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call orthonormalize_basis(X)
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `X`   :   Array of `abstract_vector` to orthonormalize. Note that this process is done
        !!              in-place. It is an `intent(inout)` argument.
        module subroutine orthonormalize_basis_rsp(X)
            !! Orthonormalizes the `abstract_vector` basis `X`
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
        end subroutine orthonormalize_basis_rsp

        module subroutine orthonormalize_basis_rdp(X)
            !! Orthonormalizes the `abstract_vector` basis `X`
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
        end subroutine orthonormalize_basis_rdp

        module subroutine orthonormalize_basis_csp(X)
            !! Orthonormalizes the `abstract_vector` basis `X`
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
        end subroutine orthonormalize_basis_csp

        module subroutine orthonormalize_basis_cdp(X)
            !! Orthonormalizes the `abstract_vector` basis `X`
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
        end subroutine orthonormalize_basis_cdp

    end interface

    interface orthogonalize_against_basis
        module subroutine orthogonalize_vector_against_basis_rsp(y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` `y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_rsp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(sp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_vector_against_basis_rsp

        module subroutine orthogonalize_basis_against_basis_rsp(Y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` basis `Y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_rsp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(sp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_basis_against_basis_rsp

        module subroutine orthogonalize_vector_against_basis_rdp(y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` `y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_rdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(dp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_vector_against_basis_rdp

        module subroutine orthogonalize_basis_against_basis_rdp(Y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` basis `Y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_rdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(dp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_basis_against_basis_rdp

        module subroutine orthogonalize_vector_against_basis_csp(y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` `y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_csp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(sp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_vector_against_basis_csp

        module subroutine orthogonalize_basis_against_basis_csp(Y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` basis `Y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_csp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(sp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_basis_against_basis_csp

        module subroutine orthogonalize_vector_against_basis_cdp(y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` `y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_cdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(dp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_vector_against_basis_cdp

        module subroutine orthogonalize_basis_against_basis_cdp(Y, X, info, if_chk_orthonormal, beta)
            !! Orthogonalizes the `abstract_vector` basis `Y` against a basis `X` of `abstract_vector`.
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_cdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(dp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine orthogonalize_basis_against_basis_cdp

    end interface

    interface biorthonormalize_bases
        !!  ### Description
        !!
        !!  Given two Krylov bases \( X \) and \( Y \), computes a symmetrically
        !!  biorthonormalized basis for their column-spans using a symmetric SVD-based
        !!  biorthogonalization. All computations are done in-place.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call biorthonormalize_bases(X, Y [, tol] [, info] [, work])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `X`     :   Array of `abstract_vector` to biorthonormalize. 
        !!                It is an `intent(inout)` argument.
        !!  - `Y`     :   Array of `abstract_vector`  to biorthonormalize. 
        !!                It is an `intent(inout)` argument.
        !!  - `tol`  (*optional*)  :  Relative tolerance for SVD truncation. Defaults to absolute tolerance. 
        !!                            It is an `intent(in)` argument.
        !!  - `info` (*optional*)  :  Integer flag. Returns the number of retained singular vectors, 
        !!                            or a negative value on error. It is an `intent(out)` argument.
        !!  - `work` (*optional*)  :  Caller-provided workspace of at least `biorthonormalize_work_size(size(X))`
        !!                            vectors, not overlapping `X` or `Y`. If absent, it is allocated internally.
        !!  @warning
        !!      This function performs standard symmetric biorthonormalization and will return an error if the bases are not of the same size.
        !!  @endwarning
        module subroutine biorthonormalize_bases_rsp(X, Y, tol, info, work)
            !! Symmetrically biorthonormalizes the two `abstract_vector` bases `X` and `Y`.
            implicit none(type, external)
            class(abstract_vector_rsp), intent(inout) :: X(:)
            !! First basis to biorthonormalize.
            class(abstract_vector_rsp), intent(inout) :: Y(:)
            !! Second basis to biorthonormalize.
            real(sp), optional, intent(in) :: tol
            !! Relative tolerance for SVD truncation (default: abs tolerance).
            integer, optional, intent(out) :: info
            !! Number of retained singular vectors, or negative on error.
            class(abstract_vector_rsp), optional, intent(inout), target :: work(:)
            !! Workspace (optional) of at least `biorthonormalize_work_size(size(X))` vectors.
        end subroutine biorthonormalize_bases_rsp
        module subroutine biorthonormalize_bases_rdp(X, Y, tol, info, work)
            !! Symmetrically biorthonormalizes the two `abstract_vector` bases `X` and `Y`.
            implicit none(type, external)
            class(abstract_vector_rdp), intent(inout) :: X(:)
            !! First basis to biorthonormalize.
            class(abstract_vector_rdp), intent(inout) :: Y(:)
            !! Second basis to biorthonormalize.
            real(dp), optional, intent(in) :: tol
            !! Relative tolerance for SVD truncation (default: abs tolerance).
            integer, optional, intent(out) :: info
            !! Number of retained singular vectors, or negative on error.
            class(abstract_vector_rdp), optional, intent(inout), target :: work(:)
            !! Workspace (optional) of at least `biorthonormalize_work_size(size(X))` vectors.
        end subroutine biorthonormalize_bases_rdp
        module subroutine biorthonormalize_bases_csp(X, Y, tol, info, work)
            !! Symmetrically biorthonormalizes the two `abstract_vector` bases `X` and `Y`.
            implicit none(type, external)
            class(abstract_vector_csp), intent(inout) :: X(:)
            !! First basis to biorthonormalize.
            class(abstract_vector_csp), intent(inout) :: Y(:)
            !! Second basis to biorthonormalize.
            real(sp), optional, intent(in) :: tol
            !! Relative tolerance for SVD truncation (default: abs tolerance).
            integer, optional, intent(out) :: info
            !! Number of retained singular vectors, or negative on error.
            class(abstract_vector_csp), optional, intent(inout), target :: work(:)
            !! Workspace (optional) of at least `biorthonormalize_work_size(size(X))` vectors.
        end subroutine biorthonormalize_bases_csp
        module subroutine biorthonormalize_bases_cdp(X, Y, tol, info, work)
            !! Symmetrically biorthonormalizes the two `abstract_vector` bases `X` and `Y`.
            implicit none(type, external)
            class(abstract_vector_cdp), intent(inout) :: X(:)
            !! First basis to biorthonormalize.
            class(abstract_vector_cdp), intent(inout) :: Y(:)
            !! Second basis to biorthonormalize.
            real(dp), optional, intent(in) :: tol
            !! Relative tolerance for SVD truncation (default: abs tolerance).
            integer, optional, intent(out) :: info
            !! Number of retained singular vectors, or negative on error.
            class(abstract_vector_cdp), optional, intent(inout), target :: work(:)
            !! Workspace (optional) of at least `biorthonormalize_work_size(size(X))` vectors.
        end subroutine biorthonormalize_bases_cdp
    end interface biorthonormalize_bases

    interface double_gram_schmidt_step
        !!  ### Description
        !!
        !!  Given an array \( X \) of `abstract_vector` and an `abstract_vector`
        !!  (or array of `abstract_vectors`) \( y \), this subroutine returns a modified
        !!  vector \( y \) orthogonal to all columns of \( X \), i.e.
        !!
        !!  \[
        !!      y \leftarrow \left( I - XX^H \right) y,
        !!  \]
        !!
        !!  using a double Gram-Schmidt process. On exit, \( y \) is orthogonal to \( X \) but
        !!  does not have unit norm. Note moreover that \( X \) is assumed to be an orthonormal
        !!  set of vectors. The function can also return the projection coefficients
        !!  \( \beta = X^H y \).
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call double_gram_schmidt_step(y, X, info [, if_chk_orthonormal] [, beta])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `y`   :   `abstract_vector` (or array of `abstract_vector`) that needs to be
        !!              orthogonalize **in-place** against \( X \). It is an `intent(inout)` argument.
        !!
        !!  - `X`   :   Array of `abstract_vector` against which \( y \) needs to be orthogonalized.
        !!              Note the function assumes that \( X \) is an orthonormal set of vectors, i.e.
        !!              \( X^H X = I \). If it this is not the case, the result is meaningless.
        !!              It is an `intent(in)` argument.
        !!
        !!  - `info`    :   `integer` Information flag.
        !!
        !!  - `if_chk_orthonormal` (*optional*) :   `logical` flag to check whether
        !!                                          \( X \) is an orthonormal set of vectors or not.
        !!                                          If the orthonormality returns `.false.`, the function raises
        !!                                          an error. Note that this check is computationally expensive
        !!                                          and should be disabled in production unless required
        !!                                          for better performance. Is is an optional `intent(in)`
        !!                                          argument. Default `.true.`.
        !!
        !!  - `beta` (*optional*)   :   `real` or `complex` array containing the coefficients \( \beta = X^H y \).
        !!                              Is is an optional `intent(out)` argument.
        module subroutine DGS_vector_against_basis_rsp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_rsp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_rsp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(sp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine DGS_vector_against_basis_rsp

        module subroutine DGS_basis_against_basis_rsp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_rsp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_rsp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(sp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine DGS_basis_against_basis_rsp

        module subroutine DGS_vector_against_basis_rdp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_rdp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_rdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(dp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine DGS_vector_against_basis_rdp

        module subroutine DGS_basis_against_basis_rdp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_rdp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_rdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            real(dp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine DGS_basis_against_basis_rdp

        module subroutine DGS_vector_against_basis_csp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_csp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_csp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(sp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine DGS_vector_against_basis_csp

        module subroutine DGS_basis_against_basis_csp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_csp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_csp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(sp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine DGS_basis_against_basis_csp

        module subroutine DGS_vector_against_basis_cdp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_cdp), intent(inout) :: y
            !! Input `abstract_vector` to orthogonalize
            class(abstract_vector_cdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(dp),                         optional, intent(out)   :: beta(:)
            !! Projection coefficients if requested
        end subroutine DGS_vector_against_basis_cdp

        module subroutine DGS_basis_against_basis_cdp(y, X, info, if_chk_orthonormal, beta)
            !! Computes one step of the double Gram-Schmidt orthogonalization process of the
            implicit none(type, external)
            !! `abstract_vector` `y` against the `abstract_vector` basis `X`
            class(abstract_vector_cdp), intent(inout) :: Y(:)
            !! Input `abstract_vector` basis to orthogonalize
            class(abstract_vector_cdp), intent(in)    :: X(:)
            !! Input `abstract_vector` basis to orthogonalize against
            integer, intent(out) :: info
            !! Information flag.
            logical,                          optional, intent(in)    :: if_chk_orthonormal
            !! Check that input Krylov vectors `X` form an orthonormal basis (expensive!). Default `.true.`.
            complex(dp),                         optional, intent(out)   :: beta(:,:)
            !! Projection coefficients if requested
        end subroutine DGS_basis_against_basis_cdp

    end interface

    interface krylov_schur
        !!  ### Description
        !!
        !!  Given a partial Krylov decomposition
        !!
        !!  \[
        !!      AX_k = X_k H_k + h_{k+1, k} x_{k+1} e_k^H,
        !!  \]
        !!
        !!  this subroutine implements the Krylov-Schur restarting strategy proposed by
        !!  Stewart [1].
        !!
        !!  **References**
        !!
        !!  - G. W. Stewart. "A Krylov-Schur algorithm for large eigenproblems".
        !!    SIAM Journal on Matrix Analysis and Applications, vol 23 (3), 2002.
        !!
        !!  ### Syntax
        !!
        !!  ```fortran
        !!      call krylov_schur(n, X, H, select_eigs [, work])
        !!  ```
        !!
        !!  ### Arguments
        !!
        !!  - `n`   :   Number of selected eigenvalues moved to the upper left-block of the
        !!              Schur matrix. It is an `intent(out)` argument.
        !!
        !!  - `X`   :   On entry, array of `abstract_vector` computed using the Arnoldi process.
        !!              On exit, the first `n` columns form an orthonormal basis for the eigenspace
        !!              associated with eigenvalues moved to the upper left-block of the Schur matrix.
        !!              It is an `intent(inout)` argument.
        !!
        !!  - `H`   :   On entry, `real` of `complex` upper Hessenberg matrix computed using the
        !!              Arnoldi process. On exit, the leading \( n \times n\) block contains the
        !!              \( S_{11} \) block of the re-ordered Schur matrix containing the selected
        !!              eigenvalues. It is an `intent(inout)` argument.
        !!
        !!  - `select_eigs` :   Procedure to select which eigenvalues to move in the upper-left
        !!                  block. It is an `intent(inout)` argument.
        !!
        !!  - `work` (optional) :   Caller-provided workspace of at least `krylov_schur_work_size(size(X))`
        !!                          vectors, not overlapping `X`. If absent, it is allocated internally.
        module procedure krylov_schur_rsp
        module procedure krylov_schur_rdp
        module procedure krylov_schur_csp
        module procedure krylov_schur_cdp
    end interface

    !----------------------------------------------------------
    !-----     ABSTRACT EIGENVALUE SELECTOR INTERFACE     -----
    !----------------------------------------------------------

    abstract interface
        function eigvals_select_sp(lambda) result(selected)
            import sp
            implicit none(type, external)
            complex(sp), intent(in) :: lambda(:)
            logical, allocatable          :: selected(:)
        end function eigvals_select_sp

        function eigvals_select_dp(lambda) result(selected)
            import dp
            implicit none(type, external)
            complex(dp), intent(in) :: lambda(:)
            logical, allocatable          :: selected(:)
        end function eigvals_select_dp

    end interface

contains

    !------------------------------------------------
    !-----     WORKSPACE SIZE QUERIES             -----
    !------------------------------------------------

    pure integer function krylov_schur_work_size(nx) result(nwork)
        !! Number of vectors required in the `work` argument of `krylov_schur`: `nx - 1`, an upper
        !! bound on the number of selected eigenvalues (the routine only uses as many as it selects).
        integer, intent(in) :: nx
        !! Size of the Krylov basis `X`.
        nwork = max(nx - 1, 0)
    end function krylov_schur_work_size

    pure integer function biorthonormalize_work_size(nx) result(nwork)
        !! Number of vectors required in the `work` argument of `biorthonormalize_bases`: `nx`,
        !! an upper bound on the number of retained singular vectors.
        integer, intent(in) :: nx
        !! Size of the bases `X` and `Y`.
        nwork = nx
    end function biorthonormalize_work_size

    !----------------------------------------
    !-----     KRYLOV-SCHUR RESTART     -----
    !----------------------------------------

    subroutine krylov_schur_rsp(n, X, H, select_eigs, work)
        character(len=*), parameter :: this_procedure = 'krylov_schur_rsp'
        integer, intent(out) :: n
        !! Number eigenvalues that have been moved to the upper
        !! left block of the Schur factorization of `H`.
        class(abstract_vector_rsp), intent(inout) :: X(:)
        !! Krylov basis.
        real(sp), intent(inout) :: H(:, :)
        !! Upper Hessenberg matrix.
        procedure(eigvals_select_sp) :: select_eigs
        !! Procedure to select the eigenvalues to move in the upper left-block.
        class(abstract_vector_rsp), optional, intent(inout), target :: work(:)
        !! Workspace (optional) of at least `krylov_schur_work_size(size(X))` vectors, allocated by
        !! the caller. It must not overlap `X`. It is shaped with `init_like`, its content is
        !! undefined on exit, and it is never freed here. If absent, it is allocated internally.

        ! Schur-related.
        real(sp) :: Z(size(H, 2), size(H, 2)), T(size(H, 2), size(H, 2))
        complex(sp) :: eigvals(size(H, 2))
        logical :: selected(size(H, 2))
        ! Miscellaneous
        integer :: kdim

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Krylov subspace dimension.
        kdim = size(X)-1

        ! Schur decomposition of the Hessenberg matrix.
        call schur(H(:size(H, 2), :), T, Z, eigvals) ; H(:size(H, 2), :) = T

        ! Eigenvalue selection of the upper left block.
        selected = select_eigs(eigvals) ; n = count(selected)

        ! Re-order the Schur decomposition and Schur basis.
        call ordschur(H(:kdim, :), Z, selected)

        ! Update the Hessenberg matrix and Krylov basis.
        block
            real(sp) :: b(size(H, 2))
            class(abstract_vector_rsp), allocatable, target :: wloc(:)
            class(abstract_vector_rsp), pointer :: Xwrk(:)
            integer :: iostat
            character(len=100) :: errmsg

            ! Work basis of n vectors: user-provided, or allocated here and released below.
            if (present(work)) then
                call prepare_workspace(work, n, X(1), this_module, this_procedure)
                Xwrk => work(1:n)
            else
                allocate(wloc(n), mold=X(1), stat=iostat, errmsg=errmsg)
                call check_allocation(iostat, errmsg, this_module, this_procedure)
                call init_like_basis(wloc, X(1))
                Xwrk => wloc
            endif

            ! Update the Krylov basis: X(:n) <- X(:kdim) Z(:, :n).
            call linear_combination(Xwrk, X(:size(H, 2)), Z(:, :n))
            call copy(X(:n), Xwrk)
            ! Residual vector moves to position n+1 (nothing to do if it is already there).
            if (n < kdim) call copy(X(n+1), X(kdim+1))
            call zero_basis(X(n+2:))

            ! Update the Hessenberg matrix.
            b = matmul(H(kdim+1, :), Z)
            H(n+1, :) = b
            H(n+2:, :) = zero_rsp
            H(:, n+1:) = zero_rsp
            
            ! Cleanup.
            if (.not. present(work)) call free_basis(wloc)
            nullify(Xwrk)
        end block

        if (time_lightkrylov()) call timer%stop(this_procedure)
    end subroutine krylov_schur_rsp

    subroutine krylov_schur_rdp(n, X, H, select_eigs, work)
        character(len=*), parameter :: this_procedure = 'krylov_schur_rdp'
        integer, intent(out) :: n
        !! Number eigenvalues that have been moved to the upper
        !! left block of the Schur factorization of `H`.
        class(abstract_vector_rdp), intent(inout) :: X(:)
        !! Krylov basis.
        real(dp), intent(inout) :: H(:, :)
        !! Upper Hessenberg matrix.
        procedure(eigvals_select_dp) :: select_eigs
        !! Procedure to select the eigenvalues to move in the upper left-block.
        class(abstract_vector_rdp), optional, intent(inout), target :: work(:)
        !! Workspace (optional) of at least `krylov_schur_work_size(size(X))` vectors, allocated by
        !! the caller. It must not overlap `X`. It is shaped with `init_like`, its content is
        !! undefined on exit, and it is never freed here. If absent, it is allocated internally.

        ! Schur-related.
        real(dp) :: Z(size(H, 2), size(H, 2)), T(size(H, 2), size(H, 2))
        complex(dp) :: eigvals(size(H, 2))
        logical :: selected(size(H, 2))
        ! Miscellaneous
        integer :: kdim

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Krylov subspace dimension.
        kdim = size(X)-1

        ! Schur decomposition of the Hessenberg matrix.
        call schur(H(:size(H, 2), :), T, Z, eigvals) ; H(:size(H, 2), :) = T

        ! Eigenvalue selection of the upper left block.
        selected = select_eigs(eigvals) ; n = count(selected)

        ! Re-order the Schur decomposition and Schur basis.
        call ordschur(H(:kdim, :), Z, selected)

        ! Update the Hessenberg matrix and Krylov basis.
        block
            real(dp) :: b(size(H, 2))
            class(abstract_vector_rdp), allocatable, target :: wloc(:)
            class(abstract_vector_rdp), pointer :: Xwrk(:)
            integer :: iostat
            character(len=100) :: errmsg

            ! Work basis of n vectors: user-provided, or allocated here and released below.
            if (present(work)) then
                call prepare_workspace(work, n, X(1), this_module, this_procedure)
                Xwrk => work(1:n)
            else
                allocate(wloc(n), mold=X(1), stat=iostat, errmsg=errmsg)
                call check_allocation(iostat, errmsg, this_module, this_procedure)
                call init_like_basis(wloc, X(1))
                Xwrk => wloc
            endif

            ! Update the Krylov basis: X(:n) <- X(:kdim) Z(:, :n).
            call linear_combination(Xwrk, X(:size(H, 2)), Z(:, :n))
            call copy(X(:n), Xwrk)
            ! Residual vector moves to position n+1 (nothing to do if it is already there).
            if (n < kdim) call copy(X(n+1), X(kdim+1))
            call zero_basis(X(n+2:))

            ! Update the Hessenberg matrix.
            b = matmul(H(kdim+1, :), Z)
            H(n+1, :) = b
            H(n+2:, :) = zero_rdp
            H(:, n+1:) = zero_rdp
            
            ! Cleanup.
            if (.not. present(work)) call free_basis(wloc)
            nullify(Xwrk)
        end block

        if (time_lightkrylov()) call timer%stop(this_procedure)
    end subroutine krylov_schur_rdp

    subroutine krylov_schur_csp(n, X, H, select_eigs, work)
        character(len=*), parameter :: this_procedure = 'krylov_schur_csp'
        integer, intent(out) :: n
        !! Number eigenvalues that have been moved to the upper
        !! left block of the Schur factorization of `H`.
        class(abstract_vector_csp), intent(inout) :: X(:)
        !! Krylov basis.
        complex(sp), intent(inout) :: H(:, :)
        !! Upper Hessenberg matrix.
        procedure(eigvals_select_sp) :: select_eigs
        !! Procedure to select the eigenvalues to move in the upper left-block.
        class(abstract_vector_csp), optional, intent(inout), target :: work(:)
        !! Workspace (optional) of at least `krylov_schur_work_size(size(X))` vectors, allocated by
        !! the caller. It must not overlap `X`. It is shaped with `init_like`, its content is
        !! undefined on exit, and it is never freed here. If absent, it is allocated internally.

        ! Schur-related.
        complex(sp) :: Z(size(H, 2), size(H, 2)), T(size(H, 2), size(H, 2))
        complex(sp) :: eigvals(size(H, 2))
        logical :: selected(size(H, 2))
        ! Miscellaneous
        integer :: kdim

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Krylov subspace dimension.
        kdim = size(X)-1

        ! Schur decomposition of the Hessenberg matrix.
        call schur(H(:size(H, 2), :), T, Z, eigvals) ; H(:size(H, 2), :) = T

        ! Eigenvalue selection of the upper left block.
        selected = select_eigs(eigvals) ; n = count(selected)

        ! Re-order the Schur decomposition and Schur basis.
        call ordschur(H(:kdim, :), Z, selected)

        ! Update the Hessenberg matrix and Krylov basis.
        block
            complex(sp) :: b(size(H, 2))
            class(abstract_vector_csp), allocatable, target :: wloc(:)
            class(abstract_vector_csp), pointer :: Xwrk(:)
            integer :: iostat
            character(len=100) :: errmsg

            ! Work basis of n vectors: user-provided, or allocated here and released below.
            if (present(work)) then
                call prepare_workspace(work, n, X(1), this_module, this_procedure)
                Xwrk => work(1:n)
            else
                allocate(wloc(n), mold=X(1), stat=iostat, errmsg=errmsg)
                call check_allocation(iostat, errmsg, this_module, this_procedure)
                call init_like_basis(wloc, X(1))
                Xwrk => wloc
            endif

            ! Update the Krylov basis: X(:n) <- X(:kdim) Z(:, :n).
            call linear_combination(Xwrk, X(:size(H, 2)), Z(:, :n))
            call copy(X(:n), Xwrk)
            ! Residual vector moves to position n+1 (nothing to do if it is already there).
            if (n < kdim) call copy(X(n+1), X(kdim+1))
            call zero_basis(X(n+2:))

            ! Update the Hessenberg matrix.
            b = matmul(H(kdim+1, :), Z)
            H(n+1, :) = b
            H(n+2:, :) = zero_csp
            H(:, n+1:) = zero_csp
            
            ! Cleanup.
            if (.not. present(work)) call free_basis(wloc)
            nullify(Xwrk)
        end block

        if (time_lightkrylov()) call timer%stop(this_procedure)
    end subroutine krylov_schur_csp

    subroutine krylov_schur_cdp(n, X, H, select_eigs, work)
        character(len=*), parameter :: this_procedure = 'krylov_schur_cdp'
        integer, intent(out) :: n
        !! Number eigenvalues that have been moved to the upper
        !! left block of the Schur factorization of `H`.
        class(abstract_vector_cdp), intent(inout) :: X(:)
        !! Krylov basis.
        complex(dp), intent(inout) :: H(:, :)
        !! Upper Hessenberg matrix.
        procedure(eigvals_select_dp) :: select_eigs
        !! Procedure to select the eigenvalues to move in the upper left-block.
        class(abstract_vector_cdp), optional, intent(inout), target :: work(:)
        !! Workspace (optional) of at least `krylov_schur_work_size(size(X))` vectors, allocated by
        !! the caller. It must not overlap `X`. It is shaped with `init_like`, its content is
        !! undefined on exit, and it is never freed here. If absent, it is allocated internally.

        ! Schur-related.
        complex(dp) :: Z(size(H, 2), size(H, 2)), T(size(H, 2), size(H, 2))
        complex(dp) :: eigvals(size(H, 2))
        logical :: selected(size(H, 2))
        ! Miscellaneous
        integer :: kdim

        if (time_lightkrylov()) call timer%start(this_procedure)

        ! Krylov subspace dimension.
        kdim = size(X)-1

        ! Schur decomposition of the Hessenberg matrix.
        call schur(H(:size(H, 2), :), T, Z, eigvals) ; H(:size(H, 2), :) = T

        ! Eigenvalue selection of the upper left block.
        selected = select_eigs(eigvals) ; n = count(selected)

        ! Re-order the Schur decomposition and Schur basis.
        call ordschur(H(:kdim, :), Z, selected)

        ! Update the Hessenberg matrix and Krylov basis.
        block
            complex(dp) :: b(size(H, 2))
            class(abstract_vector_cdp), allocatable, target :: wloc(:)
            class(abstract_vector_cdp), pointer :: Xwrk(:)
            integer :: iostat
            character(len=100) :: errmsg

            ! Work basis of n vectors: user-provided, or allocated here and released below.
            if (present(work)) then
                call prepare_workspace(work, n, X(1), this_module, this_procedure)
                Xwrk => work(1:n)
            else
                allocate(wloc(n), mold=X(1), stat=iostat, errmsg=errmsg)
                call check_allocation(iostat, errmsg, this_module, this_procedure)
                call init_like_basis(wloc, X(1))
                Xwrk => wloc
            endif

            ! Update the Krylov basis: X(:n) <- X(:kdim) Z(:, :n).
            call linear_combination(Xwrk, X(:size(H, 2)), Z(:, :n))
            call copy(X(:n), Xwrk)
            ! Residual vector moves to position n+1 (nothing to do if it is already there).
            if (n < kdim) call copy(X(n+1), X(kdim+1))
            call zero_basis(X(n+2:))

            ! Update the Hessenberg matrix.
            b = matmul(H(kdim+1, :), Z)
            H(n+1, :) = b
            H(n+2:, :) = zero_cdp
            H(:, n+1:) = zero_cdp
            
            ! Cleanup.
            if (.not. present(work)) call free_basis(wloc)
            nullify(Xwrk)
        end block

        if (time_lightkrylov()) call timer%stop(this_procedure)
    end subroutine krylov_schur_cdp

end module LightKrylov_BaseKrylov