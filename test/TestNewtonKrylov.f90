module TestNewtonKrylov
    ! Fortran Standard library.
    use iso_fortran_env
    ! Testdrive
    use testdrive, only: new_unittest, unittest_type, error_type, check
    ! LightKrylov
    use LightKrylov
    use LightKrylov_Constants
    use LightKrylov_Logger
    use LightKrylov_AbstractVectors
    use LightKrylov_NewtonKrylov
    use LightKrylov_Utils
    ! Test Utilities
    use LightKrylov_TestUtils
    use TestUtils

    implicit none (type, external)

    private

    character(len=*), parameter, private :: this_module      = 'LK_TNwtKryl'
    character(len=*), parameter, private :: this_module_long = 'LightKrylov_TestNewtonKrylov'

    public :: collect_newton_rsp_testsuite
    public :: collect_newton_rdp_testsuite
    public :: collect_newton_csp_testsuite
    public :: collect_newton_cdp_testsuite

contains

    !----------------------------------------------------------
    !-----     DEFINITION OF THE UNIT TESTS FOR NEWTON    -----
    !----------------------------------------------------------

    subroutine collect_newton_rsp_testsuite(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

         testsuite = [ &
                    new_unittest("Verify linearization consistency", test_linearization_consistency_rsp), &
                    new_unittest("Fixed point calculation", test_fixedp_rsp) &
                    ]
        return
    end subroutine collect_newton_rsp_testsuite

    subroutine test_linearization_consistency_rsp(error)
      ! Error type.
      type(error_type), allocatable, intent(out) :: error
      ! internal
      character(len=*), parameter :: this_test = "test_linearization_consistency_rsp"
      ! Roessler system
      type(roessler_rsp), allocatable :: sys
      ! State vector
      type(state_vector_rsp)    :: fp1, fp2
      real(sp), allocatable     :: orders(:)
      real(sp), parameter       :: order_tol = 1.0e-2_sp
      real(sp) :: err
      integer :: k
      character(len=256) :: msg, infomsg

      call roessler_analytical_fp_rsp(fp1, fp2)

      ! Allocate and set Roessler system and Jacobian
      sys = roessler_rsp()
      sys%jacobian = jacobian_rsp()
      ! Place system on fixed point 1
      sys%jacobian%X = fp1

      !> kind-specific defaults for eps0 and stepratio.
      call verify_system_linearization(sys, eps0=1e-01_sp, stepratio=5e-01_sp, orders=orders)
      if (size(orders) == 0) then
         err = huge(1.0_sp)
      else
         err = maxval(abs(orders - 2.0_sp))
      end if

      write(infomsg,'(A,ES8.2)') "order = 2.0 +- ", order_tol
      call get_err_str(msg, "max err: ", err)
      call check(error, err < order_tol)
      call check_test(error, this_test, info=infomsg, context=msg)
      return
    end subroutine test_linearization_consistency_rsp

    subroutine test_fixedp_rsp(error)
       ! Error type.
       type(error_type), allocatable, intent(out) :: error
       ! internal
       character(len=*), parameter :: this_test = "test_fixedp_rsp"
       ! Roessler system
       type(roessler_rsp), allocatable :: sys
       ! Initial guess
       type(state_vector_rsp), allocatable :: X, fp1, fp2
       ! Newton options
       type(newton_sp_opts) :: opts
       ! Information flag.
       integer :: info
       ! Misc
       real(sp) :: err
       character(len=256) :: msg, infomsg

       ! Allocate solution variables and reference values
       allocate(X, fp1, fp2);

       ! Newton opts
       opts = newton_sp_opts(maxiter=60, ifbisect=.false., if_print_metadata=.true.) 

       ! Allocate and set Roessler system and Jacobian
       sys = roessler_rsp()
       sys%jacobian = jacobian_rsp()
       
       call roessler_analytical_fp_rsp(fp1, fp2)

       X%x = zero_rsp
       X%y = zero_rsp
       X%z = zero_rsp
       call newton(sys, X, gmres_rsp, info, rtol=10*atol_sp, atol=10*atol_sp, options=opts)
       call X%sub(fp1)

       ! check fixed point 1 without bisection
       infomsg = 'Newton without bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_sp)
       call check_test(error, this_test, info=infomsg, context=msg)

       X%x = zero_rsp
       X%y = zero_rsp
       X%z = zero_rsp
       opts%ifbisect = .true.
       call newton(sys, X, gmres_rsp, info, rtol=10*atol_sp, atol=10*atol_sp, options=opts)
       call X%sub(fp1)
       
       ! check fixed point 1 with bisection (if necessary)
       infomsg = 'Newton with bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_sp)
       call check_test(error, this_test, info=infomsg, context=msg)

       return
    end subroutine test_fixedp_rsp
    subroutine collect_newton_rdp_testsuite(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

         testsuite = [ &
                    new_unittest("Verify linearization consistency", test_linearization_consistency_rdp), &
                    new_unittest("Fixed point calculation", test_fixedp_rdp) &
                    ]
        return
    end subroutine collect_newton_rdp_testsuite

    subroutine test_linearization_consistency_rdp(error)
      ! Error type.
      type(error_type), allocatable, intent(out) :: error
      ! internal
      character(len=*), parameter :: this_test = "test_linearization_consistency_rdp"
      ! Roessler system
      type(roessler_rdp), allocatable :: sys
      ! State vector
      type(state_vector_rdp)    :: fp1, fp2
      real(dp), allocatable     :: orders(:)
      real(dp), parameter       :: order_tol = 1.0e-3_dp
      real(dp) :: err
      integer :: k
      character(len=256) :: msg, infomsg

      call roessler_analytical_fp_rdp(fp1, fp2)

      ! Allocate and set Roessler system and Jacobian
      sys = roessler_rdp()
      sys%jacobian = jacobian_rdp()
      ! Place system on fixed point 1
      sys%jacobian%X = fp1

      !> kind-specific defaults for eps0 and stepratio.
      call verify_system_linearization(sys, eps0=1e-02_dp, stepratio=1e-01_dp, orders=orders)
      if (size(orders) == 0) then
         err = huge(1.0_dp)
      else
         err = maxval(abs(orders - 2.0_dp))
      end if

      write(infomsg,'(A,ES8.2)') "order = 2.0 +- ", order_tol
      call get_err_str(msg, "max err: ", err)
      call check(error, err < order_tol)
      call check_test(error, this_test, info=infomsg, context=msg)
      return
    end subroutine test_linearization_consistency_rdp

    subroutine test_fixedp_rdp(error)
       ! Error type.
       type(error_type), allocatable, intent(out) :: error
       ! internal
       character(len=*), parameter :: this_test = "test_fixedp_rdp"
       ! Roessler system
       type(roessler_rdp), allocatable :: sys
       ! Initial guess
       type(state_vector_rdp), allocatable :: X, fp1, fp2
       ! Newton options
       type(newton_dp_opts) :: opts
       ! Information flag.
       integer :: info
       ! Misc
       real(dp) :: err
       character(len=256) :: msg, infomsg

       ! Allocate solution variables and reference values
       allocate(X, fp1, fp2);

       ! Newton opts
       opts = newton_dp_opts(maxiter=60, ifbisect=.false., if_print_metadata=.true.) 

       ! Allocate and set Roessler system and Jacobian
       sys = roessler_rdp()
       sys%jacobian = jacobian_rdp()
       
       call roessler_analytical_fp_rdp(fp1, fp2)

       X%x = zero_rdp
       X%y = zero_rdp
       X%z = zero_rdp
       call newton(sys, X, gmres_rdp, info, rtol=10*atol_dp, atol=10*atol_dp, options=opts)
       call X%sub(fp1)

       ! check fixed point 1 without bisection
       infomsg = 'Newton without bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_dp)
       call check_test(error, this_test, info=infomsg, context=msg)

       X%x = zero_rdp
       X%y = zero_rdp
       X%z = zero_rdp
       opts%ifbisect = .true.
       call newton(sys, X, gmres_rdp, info, rtol=10*atol_dp, atol=10*atol_dp, options=opts)
       call X%sub(fp1)
       
       ! check fixed point 1 with bisection (if necessary)
       infomsg = 'Newton with bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_dp)
       call check_test(error, this_test, info=infomsg, context=msg)

       return
    end subroutine test_fixedp_rdp
    subroutine collect_newton_csp_testsuite(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

         testsuite = [ &
                    new_unittest("Verify linearization consistency", test_linearization_consistency_csp), &
                    new_unittest("Fixed point calculation", test_fixedp_csp) &
                    ]
        return
    end subroutine collect_newton_csp_testsuite

    subroutine test_linearization_consistency_csp(error)
      ! Error type.
      type(error_type), allocatable, intent(out) :: error
      ! internal
      character(len=*), parameter :: this_test = "test_linearization_consistency_csp"
      ! Roessler system
      type(roessler_csp), allocatable :: sys
      ! State vector
      type(state_vector_csp)    :: fp1, fp2
      real(sp), allocatable     :: orders(:)
      real(sp), parameter       :: order_tol = 1.0e-2_sp
      real(sp) :: err
      integer :: k
      character(len=256) :: msg, infomsg

      call roessler_analytical_fp_csp(fp1, fp2)

      ! Allocate and set Roessler system and Jacobian
      sys = roessler_csp()
      sys%jacobian = jacobian_csp()
      ! Place system on fixed point 1
      sys%jacobian%X = fp1

      !> kind-specific defaults for eps0 and stepratio.
      call verify_system_linearization(sys, eps0=1e-01_sp, stepratio=5e-01_sp, orders=orders)
      if (size(orders) == 0) then
         err = huge(1.0_sp)
      else
         err = maxval(abs(orders - 2.0_sp))
      end if

      write(infomsg,'(A,ES8.2)') "order = 2.0 +- ", order_tol
      call get_err_str(msg, "max err: ", err)
      call check(error, err < order_tol)
      call check_test(error, this_test, info=infomsg, context=msg)
      return
    end subroutine test_linearization_consistency_csp

    subroutine test_fixedp_csp(error)
       ! Error type.
       type(error_type), allocatable, intent(out) :: error
       ! internal
       character(len=*), parameter :: this_test = "test_fixedp_csp"
       ! Roessler system
       type(roessler_csp), allocatable :: sys
       ! Initial guess
       type(state_vector_csp), allocatable :: X, fp1, fp2
       ! Newton options
       type(newton_sp_opts) :: opts
       ! Information flag.
       integer :: info
       ! Misc
       real(sp) :: err
       character(len=256) :: msg, infomsg

       ! Allocate solution variables and reference values
       allocate(X, fp1, fp2);

       ! Newton opts
       opts = newton_sp_opts(maxiter=60, ifbisect=.false., if_print_metadata=.true.) 

       ! Allocate and set Roessler system and Jacobian
       sys = roessler_csp()
       sys%jacobian = jacobian_csp()
       
       call roessler_analytical_fp_csp(fp1, fp2)

       X%x = zero_csp
       X%y = zero_csp
       X%z = zero_csp
       call newton(sys, X, gmres_csp, info, rtol=10*atol_sp, atol=10*atol_sp, options=opts)
       call X%sub(fp1)

       ! check fixed point 1 without bisection
       infomsg = 'Newton without bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_sp)
       call check_test(error, this_test, info=infomsg, context=msg)

       X%x = zero_csp
       X%y = zero_csp
       X%z = zero_csp
       opts%ifbisect = .true.
       call newton(sys, X, gmres_csp, info, rtol=10*atol_sp, atol=10*atol_sp, options=opts)
       call X%sub(fp1)
       
       ! check fixed point 1 with bisection (if necessary)
       infomsg = 'Newton with bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_sp)
       call check_test(error, this_test, info=infomsg, context=msg)

       return
    end subroutine test_fixedp_csp
    subroutine collect_newton_cdp_testsuite(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

         testsuite = [ &
                    new_unittest("Verify linearization consistency", test_linearization_consistency_cdp), &
                    new_unittest("Fixed point calculation", test_fixedp_cdp) &
                    ]
        return
    end subroutine collect_newton_cdp_testsuite

    subroutine test_linearization_consistency_cdp(error)
      ! Error type.
      type(error_type), allocatable, intent(out) :: error
      ! internal
      character(len=*), parameter :: this_test = "test_linearization_consistency_cdp"
      ! Roessler system
      type(roessler_cdp), allocatable :: sys
      ! State vector
      type(state_vector_cdp)    :: fp1, fp2
      real(dp), allocatable     :: orders(:)
      real(dp), parameter       :: order_tol = 1.0e-3_dp
      real(dp) :: err
      integer :: k
      character(len=256) :: msg, infomsg

      call roessler_analytical_fp_cdp(fp1, fp2)

      ! Allocate and set Roessler system and Jacobian
      sys = roessler_cdp()
      sys%jacobian = jacobian_cdp()
      ! Place system on fixed point 1
      sys%jacobian%X = fp1

      !> kind-specific defaults for eps0 and stepratio.
      call verify_system_linearization(sys, eps0=1e-02_dp, stepratio=1e-01_dp, orders=orders)
      if (size(orders) == 0) then
         err = huge(1.0_dp)
      else
         err = maxval(abs(orders - 2.0_dp))
      end if

      write(infomsg,'(A,ES8.2)') "order = 2.0 +- ", order_tol
      call get_err_str(msg, "max err: ", err)
      call check(error, err < order_tol)
      call check_test(error, this_test, info=infomsg, context=msg)
      return
    end subroutine test_linearization_consistency_cdp

    subroutine test_fixedp_cdp(error)
       ! Error type.
       type(error_type), allocatable, intent(out) :: error
       ! internal
       character(len=*), parameter :: this_test = "test_fixedp_cdp"
       ! Roessler system
       type(roessler_cdp), allocatable :: sys
       ! Initial guess
       type(state_vector_cdp), allocatable :: X, fp1, fp2
       ! Newton options
       type(newton_dp_opts) :: opts
       ! Information flag.
       integer :: info
       ! Misc
       real(dp) :: err
       character(len=256) :: msg, infomsg

       ! Allocate solution variables and reference values
       allocate(X, fp1, fp2);

       ! Newton opts
       opts = newton_dp_opts(maxiter=60, ifbisect=.false., if_print_metadata=.true.) 

       ! Allocate and set Roessler system and Jacobian
       sys = roessler_cdp()
       sys%jacobian = jacobian_cdp()
       
       call roessler_analytical_fp_cdp(fp1, fp2)

       X%x = zero_cdp
       X%y = zero_cdp
       X%z = zero_cdp
       call newton(sys, X, gmres_cdp, info, rtol=10*atol_dp, atol=10*atol_dp, options=opts)
       call X%sub(fp1)

       ! check fixed point 1 without bisection
       infomsg = 'Newton without bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_dp)
       call check_test(error, this_test, info=infomsg, context=msg)

       X%x = zero_cdp
       X%y = zero_cdp
       X%z = zero_cdp
       opts%ifbisect = .true.
       call newton(sys, X, gmres_cdp, info, rtol=10*atol_dp, atol=10*atol_dp, options=opts)
       call X%sub(fp1)
       
       ! check fixed point 1 with bisection (if necessary)
       infomsg = 'Newton with bisection'
       err = X%norm()
       call get_err_str(msg, "max err: ", err)
       call check(error, err < rtol_dp)
       call check_test(error, this_test, info=infomsg, context=msg)

       return
    end subroutine test_fixedp_cdp

end module TestNewtonKrylov

