!*****************************************************************************************
!>
!  Tests for the Jacobians of the orbital element conversions
!  (classical and modified equinoctial):
!
!  * They are compared to 6th order central finite differences.
!  * The Jacobians of the two directions of each conversion are inverses of each other.
!  * For the classical elements, the rows that are not defined in the special cases
!    (circular or equatorial) are NaN.
!  * The partials of the modified equinoctial equations of motion w.r.t. the elements
!    and the perturbation.

    program element_partials_test

    use fortran_astrodynamics_toolkit, wp => fat_wp
    use ieee_arithmetic, only: ieee_is_nan

    implicit none

    real(wp),parameter :: mu = 398600.4418_wp !! Earth [km^3/s^2]
    real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp !! finite difference weights

    integer,parameter :: n_cases = 9
    character(len=*),dimension(n_cases),parameter :: names = [character(len=30) :: &
        'elliptical', 'high eccentricity', 'hyperbolic', 'parabolic', 'near circular', &
        'near equatorial', 'retrograde', 'near equatorial retrograde', 'low inclination, high p']
    real(wp),dimension(6,n_cases),parameter :: cases = reshape([ &
        !  p [km],       ecc,        inc,      raan,     aop,      tru [rad]
        8000.0_wp,      0.1_wp,      0.8_wp,   0.5_wp,   1.0_wp,   2.0_wp, &
        12000.0_wp,     0.9_wp,      1.2_wp,   4.0_wp,   2.5_wp,   0.3_wp, &
        20000.0_wp,     1.5_wp,      0.4_wp,   2.0_wp,   5.0_wp,  -0.7_wp, &
        20000.0_wp,     1.0_wp,      2.0_wp,   1.0_wp,   3.0_wp,   1.0_wp, &
        7000.0_wp,      1.0e-4_wp,   0.9_wp,   0.3_wp,   1.5_wp,   2.5_wp, &
        7000.0_wp,      0.05_wp,     1.0e-4_wp, 0.3_wp,  1.5_wp,   2.5_wp, &
        9000.0_wp,      0.3_wp,      2.6_wp,   5.5_wp,   0.2_wp,   4.0_wp, &
        9000.0_wp,      0.3_wp,      3.1_wp,   5.5_wp,   0.2_wp,   4.0_wp, &
        400000.0_wp,    0.6_wp,      0.05_wp,  1.0_wp,   1.0_wp,   1.0_wp ], [6,n_cases])

    !> perturbation for the modified equinoctial equations of motion (RSW frame) [km/s^2]
    real(wp),dimension(3),parameter :: scn = [2.0e-6_wp, -3.0e-6_wp, 4.0e-6_wp]

    real(wp),dimension(6) :: oe,x,evec,evecd
    real(wp),dimension(6,6) :: jac_x_oe,jac_oe_x,jac_x_e,jac_e_x,dfde
    real(wp),dimension(6,3) :: dfdscn
    integer :: i

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' element_partials_test'
    write(*,*) '---------------'
    write(*,*) ''

    do i = 1, n_cases

        write(*,'(/A)') trim(names(i))//':'
        oe = cases(:,i)

        ! classical elements:
        call orbital_elements_to_rv(mu,oe(1),oe(2),oe(3),oe(4),oe(5),oe(6),x(1:3),x(4:6),jac_x_oe)
        call check_matrix('d(rv)/d(oe)',jac_x_oe,fd_rv_oe(oe),[oe(1),1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp])
        call rv_to_orbital_elements(mu,x(1:3),x(4:6),oe(1),oe(2),oe(3),oe(4),oe(5),oe(6),jac_oe_x)
        call check_matrix('d(oe)/d(rv)',jac_oe_x,fd_oe_rv(x),x_scales(x))
        ! (the elements are less accurate near the singularities:)
        call check_inverse('classical',jac_oe_x,jac_x_oe,[oe(1),1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp],&
                           max(1.0e-9_wp,1.0e-11_wp/min(oe(2),abs(sin(oe(3))))))

        ! modified equinoctial elements (singular at 180 deg):
        call cartesian_to_equinoctial(mu,x,evec,jac_e_x)
        call check_matrix('d(mee)/d(rv)',jac_e_x,fd_e_rv(x),x_scales(x))
        call equinoctial_to_cartesian(mu,evec,x,jac_x_e)
        call check_matrix('d(rv)/d(mee)',jac_x_e,fd_rv_e(evec),[evec(1),1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp])
        call check_inverse('equinoctial',jac_e_x,jac_x_e,[evec(1),1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp],1.0e-9_wp)

        ! modified equinoctial equations of motion:
        call modified_equinoctial_derivs(mu,evec,scn,evecd,dfde,dfdscn)
        call check_matrix('d(mee eom)/d(mee)',dfde,fd_derivs_e(evec),&
                          [evec(1),1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp])
        call check_matrix('d(mee eom)/d(scn)',dfdscn,fd_derivs_scn(evec),[1.0_wp,1.0_wp,1.0_wp])

    end do

    call singular_tests()

    write(*,'(/A/)') ' all tests passed'

    contains

    function x_scales(x) result(s)
        !! the scale of each state component (for the finite difference steps and the errors)
        real(wp),dimension(6),intent(in) :: x
        real(wp),dimension(6) :: s
        s(1:3) = norm2(x(1:3))
        s(4:6) = norm2(x(4:6))
    end function x_scales

    function fd_rv_oe(oe) result(fd)
        !! finite difference partials of the state w.r.t. the classical elements
        real(wp),dimension(6),intent(in) :: oe
        real(wp),dimension(6,6) :: fd
        real(wp),dimension(6) :: e,xp,xm
        real(wp) :: h
        integer :: j,k
        fd = 0.0_wp
        do j = 1, 6
            h = 1.0e-4_wp
            if (j==1) h = 1.0e-4_wp*oe(1)
            do k = 1, 3
                e = oe; e(j) = e(j) + k*h
                call orbital_elements_to_rv(mu,e(1),e(2),e(3),e(4),e(5),e(6),xp(1:3),xp(4:6))
                e = oe; e(j) = e(j) - k*h
                call orbital_elements_to_rv(mu,e(1),e(2),e(3),e(4),e(5),e(6),xm(1:3),xm(4:6))
                fd(:,j) = fd(:,j) + coeffs(k)*(xp-xm)/h
            end do
        end do
    end function fd_rv_oe

    function fd_oe_rv(x) result(fd)
        !! finite difference partials of the classical elements w.r.t. the state
        real(wp),dimension(6),intent(in) :: x
        real(wp),dimension(6,6) :: fd
        real(wp),dimension(6,6) :: fd_small
        real(wp),dimension(6) :: oe
        real(wp) :: f_ecc,f_inc
        call rv_to_orbital_elements(mu,x(1:3),x(4:6),oe(1),oe(2),oe(3),oe(4),oe(5),oe(6))
        ! The step must be small compared to the eccentricity for the eccentricity,
        ! aop, and tru, and small compared to the inclination for the inclination,
        ! raan, and aop. Otherwise they aren't smooth functions of the state.
        ! But a smaller step is less accurate for the others.
        f_ecc = min(1.0_wp,10.0_wp*oe(2))
        f_inc = min(1.0_wp,10.0_wp*abs(sin(oe(3))))
        fd = fd_oe_rv_special(x)
        fd_small = fd_oe_rv_special(x,min(f_ecc,f_inc))
        if (f_ecc<1.0_wp) fd([2,5,6],:) = fd_small([2,5,6],:)
        if (f_inc<1.0_wp) fd([3,4,5],:) = fd_small([3,4,5],:)
    end function fd_oe_rv

    function fd_e_rv(x) result(fd)
        !! finite difference partials of the modified equinoctial elements w.r.t. the state
        real(wp),dimension(6),intent(in) :: x
        real(wp),dimension(6,6) :: fd
        real(wp),dimension(6) :: xx,ep,em,s
        real(wp) :: h
        integer :: j,k
        s = x_scales(x)
        fd = 0.0_wp
        do j = 1, 6
            h = 1.0e-4_wp*s(j)
            do k = 1, 3
                xx = x; xx(j) = xx(j) + k*h
                call cartesian_to_equinoctial(mu,xx,ep)
                xx = x; xx(j) = xx(j) - k*h
                call cartesian_to_equinoctial(mu,xx,em)
                fd(:,j) = fd(:,j) + coeffs(k)*angle_diff(ep,em,6)/h
            end do
        end do
    end function fd_e_rv

    function fd_rv_e(evec) result(fd)
        !! finite difference partials of the state w.r.t. the modified equinoctial elements
        real(wp),dimension(6),intent(in) :: evec
        real(wp),dimension(6,6) :: fd
        real(wp),dimension(6) :: e,xp,xm
        real(wp) :: h
        integer :: j,k
        fd = 0.0_wp
        do j = 1, 6
            h = 1.0e-4_wp
            if (j==1) h = 1.0e-4_wp*evec(1)
            do k = 1, 3
                e = evec; e(j) = e(j) + k*h
                call equinoctial_to_cartesian(mu,e,xp)
                e = evec; e(j) = e(j) - k*h
                call equinoctial_to_cartesian(mu,e,xm)
                fd(:,j) = fd(:,j) + coeffs(k)*(xp-xm)/h
            end do
        end do
    end function fd_rv_e

    function fd_derivs_e(evec) result(fd)
        !! finite difference partials of the equinoctial rates w.r.t. the elements
        real(wp),dimension(6),intent(in) :: evec
        real(wp),dimension(6,6) :: fd
        real(wp),dimension(6) :: e,fp,fm
        real(wp) :: h
        integer :: j,k
        fd = 0.0_wp
        do j = 1, 6
            h = 1.0e-4_wp
            if (j==1) h = 1.0e-4_wp*evec(1)
            do k = 1, 3
                e = evec; e(j) = e(j) + k*h
                call modified_equinoctial_derivs(mu,e,scn,fp)
                e = evec; e(j) = e(j) - k*h
                call modified_equinoctial_derivs(mu,e,scn,fm)
                fd(:,j) = fd(:,j) + coeffs(k)*(fp-fm)/h
            end do
        end do
    end function fd_derivs_e

    function fd_derivs_scn(evec) result(fd)
        !! finite difference partials of the equinoctial rates w.r.t. the perturbation
        !! (they are linear, so a central difference is exact, except for roundoff)
        real(wp),dimension(6),intent(in) :: evec
        real(wp),dimension(6,3) :: fd
        real(wp),dimension(3) :: d
        real(wp),dimension(6) :: fp,fm
        real(wp),parameter :: h = 1.0e-3_wp
        integer :: j
        do j = 1, 3
            d = 0.0_wp; d(j) = h
            call modified_equinoctial_derivs(mu,evec,scn+d,fp)
            call modified_equinoctial_derivs(mu,evec,scn-d,fm)
            fd(:,j) = (fp-fm)/(2.0_wp*h)
        end do
    end function fd_derivs_scn

    pure function angle_diff(a,b,i1) result(d)
        !! `a-b`, where the elements from `i1` on are angles (wrapped to [-pi,pi])
        real(wp),dimension(6),intent(in) :: a,b
        integer,intent(in) :: i1
        real(wp),dimension(6) :: d
        d = a - b
        d(i1:) = atan2(sin(d(i1:)),cos(d(i1:)))
    end function angle_diff

    subroutine check_matrix(what,jac,fd,col_scales)
        !! Compare a Jacobian to finite differences. The error of each column is
        !! scaled by the size of the variable, so that they can be compared.
        character(len=*),intent(in) :: what
        real(wp),dimension(:,:),intent(in) :: jac,fd
        real(wp),dimension(:),intent(in) :: col_scales !! one for each column
        real(wp),parameter :: tol = 1.0e-8_wp
        real(wp) :: err
        integer :: i,j
        err = 0.0_wp
        do i = 1, size(jac,1)
            do j = 1, size(jac,2)
                ! relative to the largest partial in the row (written so that NaNs also fail):
                if (.not. abs(jac(i,j)-fd(i,j))*col_scales(j) <= &
                          tol*maxval(abs(fd(i,:))*col_scales)) then
                    write(*,'(A,2I3,3ES14.5)') ' row, column, jac, fd, diff: ',i,j,jac(i,j),fd(i,j),jac(i,j)-fd(i,j)
                    error stop 'test failed: '//what
                end if
                err = max(err, abs(jac(i,j)-fd(i,j))*col_scales(j)/maxval(abs(fd(i,:))*col_scales))
            end do
        end do
        write(*,'(A40,1X,ES10.2)') what//' vs. finite differences', err
    end subroutine check_matrix

    subroutine check_inverse(what,jac1,jac2,scales,tol)
        !! check that `jac1*jac2` is the identity matrix
        character(len=*),intent(in) :: what
        real(wp),dimension(6,6),intent(in) :: jac1 !! partials of the elements w.r.t. the state
        real(wp),dimension(6,6),intent(in) :: jac2 !! partials of the state w.r.t. the elements
        real(wp),dimension(6),intent(in) :: scales !! scales of the elements
        real(wp),intent(in) :: tol
        real(wp),dimension(6,6) :: m
        real(wp) :: err
        integer :: i,j
        m = matmul(jac1,jac2)
        do i = 1, 6
            m(i,i) = m(i,i) - 1.0_wp
            do j = 1, 6
                m(i,j) = m(i,j)*scales(j)/scales(i)
            end do
        end do
        err = maxval(abs(m))
        write(*,'(A40,1X,ES10.2)') what//' inverse', err
        if (.not. err <= tol) error stop 'test failed: '//what//' inverse'
    end subroutine check_inverse

    subroutine singular_tests()
        !! The classical elements in the special cases.
        real(wp),dimension(6,6) :: jac
        real(wp),dimension(6) :: e
        logical,dimension(6) :: undefined
        integer :: i

        write(*,'(/A)') 'special cases:'
        do i = 1, 4
            e = [8000.0_wp, 0.1_wp, 0.8_wp, 0.5_wp, 1.0_wp, 2.0_wp]
            select case (i)
            case(1); e(2) = 0.0_wp                    ! circular
                undefined = [.false.,.true.,.false.,.false.,.true.,.true.]
            case(2); e(3) = 0.0_wp                    ! equatorial
                undefined = [.false.,.false.,.true.,.true.,.true.,.false.]
            case(3); e(3) = pi                        ! equatorial retrograde
                undefined = [.false.,.false.,.true.,.true.,.true.,.false.]
            case(4); e(2) = 0.0_wp; e(3) = 0.0_wp     ! circular and equatorial
                undefined = [.false.,.true.,.true.,.true.,.true.,.true.]
            end select
            call orbital_elements_to_rv(mu,e(1),e(2),e(3),e(4),e(5),e(6),x(1:3),x(4:6))
            call rv_to_orbital_elements(mu,x(1:3),x(4:6),e(1),e(2),e(3),e(4),e(5),e(6),jac)
            if (any(any(ieee_is_nan(jac),dim=2) .neqv. undefined) .or. &
                any(all(ieee_is_nan(jac),dim=2) .neqv. undefined)) then
                write(*,*) 'NaN rows:', any(ieee_is_nan(jac),dim=2)
                error stop 'test failed: undefined rows of the jacobian'
            end if
            ! the other rows are still correct:
            call check_rows(jac,fd_oe_rv_special(x),.not. undefined)
        end do
        write(*,'(A)') ' the undefined rows are NaN, and the others are correct'
    end subroutine singular_tests

    function fd_oe_rv_special(x,factor) result(fd)
        !! finite difference partials of the classical elements w.r.t. the state
        real(wp),dimension(6),intent(in) :: x
        real(wp),intent(in),optional :: factor !! step size factor [default is 1]
        real(wp),dimension(6,6) :: fd
        real(wp),dimension(6) :: xx,ep,em,s
        integer :: j,k
        real(wp) :: h
        s = x_scales(x)
        fd = 0.0_wp
        do j = 1, 6
            h = 1.0e-4_wp*s(j)
            if (present(factor)) h = h*factor
            do k = 1, 3
                xx = x; xx(j) = xx(j) + k*h
                call rv_to_orbital_elements(mu,xx(1:3),xx(4:6),ep(1),ep(2),ep(3),ep(4),ep(5),ep(6))
                xx = x; xx(j) = xx(j) - k*h
                call rv_to_orbital_elements(mu,xx(1:3),xx(4:6),em(1),em(2),em(3),em(4),em(5),em(6))
                fd(:,j) = fd(:,j) + coeffs(k)*angle_diff(ep,em,3)/h
            end do
        end do
    end function fd_oe_rv_special

    subroutine check_rows(jac,fd,rows)
        !! compare the specified rows of a Jacobian to finite differences
        real(wp),dimension(6,6),intent(in) :: jac,fd
        logical,dimension(6),intent(in) :: rows
        real(wp),dimension(6) :: s
        integer :: i
        s = x_scales(x)
        do i = 1, 6
            if (.not. rows(i)) cycle
            if (.not. maxval(abs(jac(i,:)-fd(i,:))*s) <= 1.0e-8_wp*maxval(abs(fd(i,:))*s)) then
                write(*,*) 'row ',i
                write(*,*) 'jac: ',jac(i,:)
                write(*,*) 'fd:  ',fd(i,:)
                error stop 'test failed: defined rows of the jacobian in a special case'
            end if
        end do
    end subroutine check_rows

!*****************************************************************************************
    end program element_partials_test
!*****************************************************************************************
