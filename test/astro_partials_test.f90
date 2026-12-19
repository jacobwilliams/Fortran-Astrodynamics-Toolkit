!*****************************************************************************************
!>
!  Unit tests for the [[astro_partials_module]]:
!
!  * [[pines_gravity]] acceleration vs. the [[geopotential_module]] models,
!    and its gradient vs. finite differences of the acceleration.
!  * [[pointmass_gravity_gradient]] and [[third_body_gravity_gradient]]
!    vs. finite differences of the accelerations.
!  * [[two_body_rotating_frame_matrices]] vs. the [[two_body_rotating_frame]]
!    transformation, and the time derivatives vs. finite differences.
!
!@note This requires the `GGM03C.GEO` gravity file and the JPL DE421 ephemeris file.

    program astro_partials_test

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'   !! gravity coefficient file
    character(len=*),parameter :: ephfile  = './eph/JPLEPH.421'    !! JPL DE421 ephemeris file

    real(wp),parameter :: mu_earth = 398600.4418_wp !! [km^3/s^2]

    !> test points [km]
    real(wp),dimension(3,6),parameter :: rtest = reshape([&
         4000.0_wp, -3000.0_wp,  5000.0_wp, &
        -1000.0_wp,  6500.0_wp,  -800.0_wp, &
         6800.0_wp,     0.0_wp,     0.0_wp, &  ! on the x-axis
            0.0_wp,     0.0_wp,  6700.0_wp, &  ! over the north pole
            0.0_wp,     0.0_wp, -7000.0_wp, &  ! over the south pole
       -20000.0_wp, 35000.0_wp, 60000.0_wp],[3,6])

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' astro_partials_test'
    write(*,*) '---------------'
    write(*,*) ''

    call test_pines()
    call test_point_mass()
    call test_rotating_frame_vs_ephemeris()
    call test_rotating_frame_derivatives()

    write(*,*) ''
    write(*,*) 'all tests passed'

    contains
!*****************************************************************************************

!*****************************************************************************************
    subroutine test_pines()

    !! test the [[pines_gravity]] acceleration and gradient

    integer,parameter :: nmodel = 20 !! degree and order of the models
    integer,dimension(2,7),parameter :: nm = reshape([&
        20,20, 20,7, 20,0, 8,8, 8,3, 2,2, 2,0],[2,7]) !! degree and order to test

    type(geopotential_model_pines) :: model
    type(geopotential_model_normalized_pines) :: norm_pines
    real(wp),dimension(3) :: r,a,a1,a_fat,a_pert
    real(wp),dimension(3,3) :: grad,grad_fd,grad_pert
    logical :: status_ok
    integer :: i,k,n,m

    call model%initialize(gravfile,nmodel,nmodel,status_ok)
    if (.not. status_ok) error stop 'Error initializing the gravity model.'
    call norm_pines%initialize(gravfile,nmodel,nmodel,status_ok)
    if (.not. status_ok) error stop 'Error initializing the gravity model.'

    do k = 1, size(nm,2)

        n = nm(1,k)
        m = nm(2,k)

        do i = 1, size(rtest,2)

            r = rtest(:,i)
            call pines_gravity(r,n,m,model%re,model%mu,model%cnm,model%snm,a,grad)

            ! the acceleration doesn't depend on whether the gradient is computed:
            call pines_gravity(r,n,m,model%re,model%mu,model%cnm,model%snm,a1)
            call check('pines_gravity acceleration without the gradient', a1, a, zero)

            ! compare to the other models:
            call norm_pines%get_acc(r,n,m,a_fat)
            call check('pines_gravity vs normalized pines', a, a_fat, 1.0e-13_wp)
            if (n==m) then ! (the unnormalized model ignores the order)
                call model%get_acc(r,n,m,a_fat)
                call check('pines_gravity vs pines', a, a_fat, 1.0e-13_wp)
            end if

            ! gradient. also check the harmonics by themselves, since they are
            ! much smaller than the central body term:
            grad_fd = pines_gradient_fd(r,n,m,model)
            call check('pines_gravity gradient', reshape(grad,[9]), reshape(grad_fd,[9]), 1.0e-10_wp)
            a_pert    = a + model%mu/norm2(r)**3 * r
            grad_pert = grad - pointmass_gravity_gradient(r,model%mu)
            grad_fd   = grad_fd - pointmass_gravity_gradient(r,model%mu)
            if (norm2(r) < 10000.0_wp) then
                if (.not. norm2(a_pert) > 1.0e-4_wp*norm2(a)) error stop 'astro_partials_test failed: no harmonics'
                call check('pines_gravity gradient (harmonics)', &
                           reshape(grad_pert,[9]), reshape(grad_fd,[9]), 1.0e-7_wp)
            end if

            ! symmetric, and satisfies Laplace's equation:
            call check('pines_gravity gradient symmetry', &
                       reshape(grad,[9]), reshape(transpose(grad),[9]), zero)
            if (.not. abs(matrix_trace(3,grad)) <= 1.0e-13_wp*maxval(abs(grad))) &
                error stop 'astro_partials_test failed: pines_gravity gradient trace'

        end do
    end do

    ! without the harmonics (degree 1 is not used), it is a point mass:
    do n = 0, 1
        do i = 1, size(rtest,2)
            r = rtest(:,i)
            call pines_gravity(r,n,n,model%re,model%mu,model%cnm,model%snm,a,grad)
            call check('pines_gravity point mass', a, -model%mu/norm2(r)**3 * r, 1.0e-14_wp)
            call check('pines_gravity point mass gradient', reshape(grad,[9]), &
                       reshape(pointmass_gravity_gradient(r,model%mu),[9]), 1.0e-14_wp)
        end do
    end do

    call model%destroy()
    call norm_pines%destroy()

    write(*,*) 'pines_gravity: passed'

    end subroutine test_pines
!*****************************************************************************************

!*****************************************************************************************
    function pines_gradient_fd(r,n,m,model) result(grad)

    !! gradient of the [[pines_gravity]] acceleration using finite differences.

    real(wp),dimension(3),intent(in) :: r
    integer,intent(in) :: n
    integer,intent(in) :: m
    type(geopotential_model_pines),intent(in) :: model
    real(wp),dimension(3,3) :: grad

    real(wp),dimension(3,-3:3) :: a
    real(wp),dimension(3) :: rp
    real(wp) :: h
    integer :: i,j

    h = 2.0e-3_wp * norm2(r)
    do j = 1, 3
        do i = -3, 3
            rp = r
            rp(j) = rp(j) + i*h
            call pines_gravity(rp,n,m,model%re,model%mu,model%cnm,model%snm,a(:,i))
        end do
        grad(:,j) = central_difference(a,h)
    end do

    end function pines_gradient_fd
!*****************************************************************************************

!*****************************************************************************************
    subroutine test_point_mass()

    !! test [[pointmass_gravity_gradient]] and [[third_body_gravity_gradient]]

    real(wp),dimension(3),parameter :: rb = [300000.0_wp, -200000.0_wp, 50000.0_wp] !! third body position [km]

    real(wp),dimension(3,-3:3) :: a,a3,a3_alt
    real(wp),dimension(3,3) :: grad,grad3,grad3_alt
    real(wp),dimension(3) :: r
    real(wp) :: h,h3
    integer :: i,j,k

    ! simple case: the gradient is mu/r^3 * diag(2,-1,-1)
    call check('pointmass_gravity_gradient on the x-axis', &
               reshape(pointmass_gravity_gradient([two,zero,zero],eight),[9]), &
               [two,zero,zero, zero,-one,zero, zero,zero,-one], 1.0e-15_wp)

    do i = 1, size(rtest,2)
        h  = 2.0e-3_wp * norm2(rtest(:,i))
        h3 = 2.0e-3_wp * norm2(rtest(:,i)-rb)
        do j = 1, 3
            do k = -3, 3
                r = rtest(:,i)
                r(j) = r(j) + k*h
                a(:,k) = -mu_earth/norm2(r)**3 * r
                r = rtest(:,i)
                r(j) = r(j) + k*h3
                call third_body_gravity(r,rb,mu_earth,a3(:,k))
                call third_body_gravity_alt(r,rb,mu_earth,a3_alt(:,k))
            end do
            grad(:,j)      = central_difference(a,h)
            grad3(:,j)     = central_difference(a3,h3)
            grad3_alt(:,j) = central_difference(a3_alt,h3)
        end do
        call check('pointmass_gravity_gradient', &
                   reshape(pointmass_gravity_gradient(rtest(:,i),mu_earth),[9]), reshape(grad,[9]), 1.0e-10_wp)
        call check('third_body_gravity_gradient', &
                   reshape(third_body_gravity_gradient(rtest(:,i),rb,mu_earth),[9]), reshape(grad3,[9]), 1.0e-10_wp)
        call check('third_body_gravity_gradient (alt)', &
                   reshape(third_body_gravity_gradient(rtest(:,i),rb,mu_earth),[9]), reshape(grad3_alt,[9]), 1.0e-10_wp)
    end do

    write(*,*) 'point mass gradients: passed'

    end subroutine test_point_mass
!*****************************************************************************************

!*****************************************************************************************
    subroutine test_rotating_frame_vs_ephemeris()

    !! compare the [[two_body_rotating_frame_matrices]] matrices to
    !! the [[two_body_rotating_frame]] transformation.

    type(jpl_ephemeris) :: eph
    type(icrf_frame) :: inertial
    type(two_body_rotating_frame) :: rotating
    real(wp),dimension(6,6) :: m,n,m_fat,n_fat
    real(wp),dimension(6) :: rv
    real(wp) :: et
    logical :: status_ok
    integer :: i,j

    call eph%initialize(filename=ephfile,status_ok=status_ok)
    if (.not. status_ok) error stop 'Error initializing DE421 ephemeris.'

    inertial = icrf_frame(b=body_moon)

    do i = 0, 10

        et = i * 1.0e7_wp
        call eph%get_rv(et,body_moon,body_earth,rv,status_ok)
        if (.not. status_ok) error stop 'Error getting the state of the Moon.'
        call two_body_rotating_frame_matrices(rv,rv(4:6),[zero,zero,zero],m=m,n=n)

        ! get the columns of the matrices by transforming the unit vectors:
        rotating = two_body_rotating_frame(body_earth,body_moon,center_at_secondary_body,et)
        do j = 1, 6
            call inertial%transform(identity_6x6(:,j),rotating,et,eph,m_fat(:,j),status_ok)
            if (.not. status_ok) error stop 'Error in state transformation.'
            call rotating%transform(identity_6x6(:,j),inertial,et,eph,n_fat(:,j),status_ok)
            if (.not. status_ok) error stop 'Error in state transformation.'
        end do

        call check_matrix('M vs two_body_rotating_frame', m, m_fat, 1.0e-13_wp)
        call check_matrix('N vs two_body_rotating_frame', n, n_fat, 1.0e-13_wp)

    end do

    call eph%close()

    write(*,*) 'two_body_rotating_frame_matrices vs two_body_rotating_frame: passed'

    end subroutine test_rotating_frame_vs_ephemeris
!*****************************************************************************************

!*****************************************************************************************
    subroutine test_rotating_frame_derivatives()

    !! check the [[two_body_rotating_frame_matrices]] inverse
    !! and time derivatives, using an analytic trajectory.

    real(wp),parameter :: h = 2000.0_wp !! finite difference step [sec]

    real(wp),dimension(6,6,-3:3) :: m,n
    real(wp),dimension(6,6) :: mdot,ndot,m1,mdot1,n1,ndot1
    real(wp),dimension(6) :: rv
    real(wp),dimension(3) :: rdot,vdot
    real(wp) :: t
    integer :: i,k

    do i = 0, 5

        t = i * 4.0e5_wp

        do k = -3, 3
            call trajectory(t+k*h,rv,rdot,vdot)
            call two_body_rotating_frame_matrices(rv,rdot,vdot,m=m(:,:,k),n=n(:,:,k))
        end do
        call trajectory(t,rv,rdot,vdot)
        call two_body_rotating_frame_matrices(rv,rdot,vdot,m1,mdot,n1,ndot)

        call check_matrix('M*N', matmul(m1,n1), identity_6x6, 1.0e-14_wp)
        call check_matrix('dM/dt', mdot, reshape(central_difference(reshape(m,[36,7]),h),[6,6]), 1.0e-9_wp)
        call check_matrix('dN/dt', ndot, reshape(central_difference(reshape(n,[36,7]),h),[6,6]), 1.0e-9_wp)

        ! the outputs don't depend on which of the others are present:
        call check_matrix('M only', m(:,:,0), m1, zero)
        call check_matrix('N only', n(:,:,0), n1, zero)
        call two_body_rotating_frame_matrices(rv,rdot,vdot,mdot=mdot1)
        call check_matrix('dM/dt only', mdot1, mdot, zero)
        call two_body_rotating_frame_matrices(rv,rdot,vdot,ndot=ndot1)
        call check_matrix('dN/dt only', ndot1, ndot, zero)

    end do

    write(*,*) 'two_body_rotating_frame_matrices derivatives: passed'

    end subroutine test_rotating_frame_derivatives
!*****************************************************************************************

!*****************************************************************************************
    pure subroutine trajectory(t,rv,rdot,vdot)

    !! A Moon-like trajectory, and its exact time derivatives. The orbit plane is
    !! not fixed, and the velocity is not exactly the derivative of the position,
    !! or parallel to it (which can be the case for an interpolated ephemeris).

    real(wp),intent(in) :: t !! time [sec]
    real(wp),dimension(6),intent(out) :: rv
    real(wp),dimension(3),intent(out) :: rdot
    real(wp),dimension(3),intent(out) :: vdot

    real(wp),parameter :: w = 2.66e-6_wp  !! orbit rate [rad/s]
    real(wp),parameter :: a = 384400.0_wp !! distance [km]
    real(wp),dimension(3),parameter :: b = [1.02_wp, 0.97_wp, 1.05_wp] !! velocity scale factors

    real(wp) :: c,s

    c = cos(w*t)
    s = sin(w*t)
    rv(1:3) = a*[c, 0.95_wp*s, 0.3_wp*s + 0.1_wp*c*c]
    rdot    = a*w*[-s, 0.95_wp*c, 0.3_wp*c - 0.2_wp*s*c]
    rv(4:6) = b*rdot
    vdot    = b*a*w*w*[-c, -0.95_wp*s, -0.3_wp*s - 0.2_wp*(c*c - s*s)]

    end subroutine trajectory
!*****************************************************************************************

!*****************************************************************************************
    pure function central_difference(f,h) result(df)

    !! sixth-order central difference

    real(wp),dimension(:,:),intent(in) :: f  !! function at `[-3h,-2h,-h,0,h,2h,3h]`
    real(wp),intent(in) :: h !! step size
    real(wp),dimension(size(f,1)) :: df

    df = (45.0_wp*(f(:,5)-f(:,3)) - 9.0_wp*(f(:,6)-f(:,2)) + (f(:,7)-f(:,1))) / (60.0_wp*h)

    end function central_difference
!*****************************************************************************************

!*****************************************************************************************
    subroutine check_matrix(name,actual,expected,rtol)

    !! check each 3x3 block of a 6x6 matrix separately,
    !! since they have different units and magnitudes.

    character(len=*),intent(in) :: name
    real(wp),dimension(6,6),intent(in) :: actual
    real(wp),dimension(6,6),intent(in) :: expected
    real(wp),intent(in) :: rtol !! relative tolerance

    integer :: i,j

    do i = 1, 4, 3
        do j = 1, 4, 3
            call check(name, reshape(actual(i:i+2,j:j+2),[9]), reshape(expected(i:i+2,j:j+2),[9]), rtol)
        end do
    end do

    end subroutine check_matrix
!*****************************************************************************************

!*****************************************************************************************
    subroutine check(name,actual,expected,rtol)

    !! stop if the values are not the same (also if there are any NaNs)

    character(len=*),intent(in) :: name
    real(wp),dimension(:),intent(in) :: actual
    real(wp),dimension(:),intent(in) :: expected
    real(wp),intent(in) :: rtol !! tolerance, relative to the largest expected value
                                !! (absolute if they are all zero)

    real(wp) :: scale,err

    scale = maxval(abs(expected))
    if (scale == zero) scale = one
    err = norm2(actual-expected)/scale

    if (.not. (err <= rtol)) then
        write(*,*) 'actual:   ', actual
        write(*,*) 'expected: ', expected
        write(*,*) 'error:    ', err
        error stop 'astro_partials_test failed: '//name
    end if

    end subroutine check
!*****************************************************************************************

!*****************************************************************************************
    end program astro_partials_test
!*****************************************************************************************
