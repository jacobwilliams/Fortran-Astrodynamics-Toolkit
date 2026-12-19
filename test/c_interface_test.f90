!*****************************************************************************************
!>
!  Unit tests for [[c_interface_module]]. The routines are called using
!  their C names, in the same way that they would be from C or Python.

module c_interface_test_module

    use iso_c_binding

    implicit none

    interface
        function initialize_geopotential_model(itype,gravfile,n,m) &
            result(cp) bind(c,name='initialize_geopotential_model')
            import :: c_int,c_ptr
            implicit none
            integer(c_int),intent(in),value :: itype
            type(c_ptr),intent(in),value :: gravfile
            integer(c_int),intent(in),value :: n
            integer(c_int),intent(in),value :: m
            type(c_ptr) :: cp
        end function initialize_geopotential_model
        subroutine destroy_geopotential_model(cp) bind(c,name='destroy_geopotential_model')
            import :: c_ptr
            implicit none
            type(c_ptr),intent(in),value :: cp
        end subroutine destroy_geopotential_model
        subroutine get_acceleration(cp,n,m,rvec,acc) bind(c,name='get_acceleration')
            import :: c_int,c_ptr,c_double
            implicit none
            type(c_ptr),intent(in),value :: cp
            integer(c_int),intent(in),value :: n
            integer(c_int),intent(in),value :: m
            real(c_double),dimension(3),intent(in) :: rvec
            real(c_double),dimension(3),intent(out) :: acc
        end subroutine get_acceleration
        subroutine return_a_string(ival,buffer) bind(c,name='return_a_string')
            import :: c_int,c_ptr
            implicit none
            integer(c_int),intent(in),value :: ival
            type(c_ptr),intent(inout) :: buffer
        end subroutine return_a_string
    end interface

end module c_interface_test_module

program c_interface_test

    use fortran_astrodynamics_toolkit, wp => fat_wp
    use c_interface_test_module

    implicit none

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'
    integer(c_int),parameter :: n = 8_c_int !! degree and order
    real(c_double),dimension(3),parameter :: r = [7000.0_c_double,-1000.0_c_double,2000.0_c_double]

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' c_interface_test'
    write(*,*) '---------------'
    write(*,*) ''

    call test_geopotential()
    call test_string()

    write(*,*) ''
    write(*,*) 'all c_interface_tests passed'

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check a logical condition.

    subroutine check(passed,name)

    logical,intent(in) :: passed
    character(len=*),intent(in) :: name

    if (.not. passed) then
        write(*,*) 'FAILED: ', name
        error stop 'c_interface_test failed'
    end if

    end subroutine check
!*****************************************************************************************

!*****************************************************************************************
!>
!  The acceleration must be the same as calling the Fortran class.

    subroutine test_geopotential()

    character(kind=c_char,len=:),allocatable,target :: filename !! C string
    type(geopotential_model_mueller) :: g
    type(c_ptr) :: cp
    logical :: status_ok
    real(wp),dimension(3) :: acc
    real(c_double),dimension(3) :: acc_c
    integer(c_int) :: i

    filename = gravfile//c_null_char
    cp = initialize_geopotential_model(1_c_int,c_loc(filename),n,n)
    call check(c_associated(cp),'initialize_geopotential_model')

    call g%initialize(gravfile,int(n),int(n),status_ok)
    call check(status_ok,'geopotential model')

    do i = 2_c_int, n, 2_c_int
        call g%get_acc(real(r,wp),int(i),int(i),acc)
        call get_acceleration(cp,i,i,r,acc_c)
        call check(all(abs(acc_c-real(acc,c_double))<=1.0e-15_c_double),'get_acceleration')
        call check(dot_product(acc_c,r)<0.0_c_double,'get_acceleration: direction')
    end do

    call destroy_geopotential_model(cp)
    call g%destroy()

    ! a null pointer is returned if there is a problem:
    filename = 'this_file_does_not_exist.GEO'//c_null_char
    cp = initialize_geopotential_model(1_c_int,c_loc(filename),n,n)
    call check(.not. c_associated(cp),'initialize_geopotential_model: missing file')

    end subroutine test_geopotential
!*****************************************************************************************

!*****************************************************************************************
!>
!  Copy a string to a C buffer.

    subroutine test_string()

    character(kind=c_char,len=6),target :: buffer
    type(c_ptr) :: cp

    ! part of the buffer:
    buffer = 'abcde'//c_null_char
    cp = c_loc(buffer)
    call return_a_string(3_c_int,cp)
    call check(buffer=='***de'//c_null_char,'return_a_string')

    ! it can not go past the end of the buffer:
    buffer = 'abcde'//c_null_char
    cp = c_loc(buffer)
    call return_a_string(10_c_int,cp)
    call check(buffer=='*****'//c_null_char,'return_a_string: truncated')

    end subroutine test_string
!*****************************************************************************************

!*****************************************************************************************
end program c_interface_test
!*****************************************************************************************
