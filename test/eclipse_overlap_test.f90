!*****************************************************************************************
!>
!  Tests for the overlap of disks and the solar fraction with more than one
!  eclipsing body:
!
!  * [[disk_intersection_area]] is compared to closed forms, and to a quadrature of the
!    chord length for every topology and for random disks. Its derivatives are
!    compared to 6th order central finite differences.
!  * [[solar_fraction_multi]] with one body is the same as [[solar_fraction_alt]].
!  * [[solar_fraction_multi]] with more than one body is compared to a quadrature
!    of the union of the disks on the Sun, and its gradient to finite differences.

    module eclipse_overlap_test_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    public

    real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp !! finite difference weights
    real(wp),parameter :: au = 149597870.7_wp !! [km]
    real(wp),parameter :: rs = 696000.0_wp    !! radius of the Sun [km]

    integer :: n_failed = 0
    integer :: seed = 12345 !! for the random numbers

    contains
!*****************************************************************************************

    subroutine check(name, value, expected, tol)
        !! check a value, with an absolute tolerance
        character(len=*),intent(in) :: name
        real(wp),intent(in) :: value, expected, tol
        real(wp) :: err
        err = abs(value-expected)
        if (.not. err<=tol) then
            n_failed = n_failed + 1
            write(*,'(A,1X,A,3(1X,ES12.4))') 'FAIL:', name, value, expected, err
        else
            write(*,'(A,1X,A,1X,ES10.2)') 'pass:', name, err
        end if
    end subroutine check

    subroutine check_true(name, ok)
        character(len=*),intent(in) :: name
        logical,intent(in) :: ok
        if (.not. ok) then
            n_failed = n_failed + 1
            write(*,'(A,1X,A)') 'FAIL:', name
        else
            write(*,'(A,1X,A)') 'pass:', name
        end if
    end subroutine check_true

    real(wp) function random_in(a,b)
        !! a random number in `[a,b]` (a simple generator, so the tests are repeatable)
        real(wp),intent(in) :: a, b
        seed = modulo(seed*16807, 2147483647)
        random_in = a + (b-a) * real(seed,wp) / 2147483647.0_wp
    end function random_in

!*****************************************************************************************
!  disks

    subroutine disk_tests()

        real(wp),dimension(2,5) :: c
        real(wp),dimension(5) :: r
        real(wp) :: area, d, expected
        integer :: i, j, n, n_nonzero
        character(len=40) :: name

        ! closed forms
        call check('one disk', area_of(reshape([0.3_wp,-0.2_wp],[2,1]),[0.7_wp]), pi*0.49_wp, 1.0e-15_wp)
        call check('disjoint', area_of(reshape([0.0_wp,0.0_wp, 2.0_wp,0.0_wp],[2,2]),[1.0_wp,0.9_wp]), 0.0_wp, 0.0_wp)
        call check('tangent', area_of(reshape([0.0_wp,0.0_wp, 2.0_wp,0.0_wp],[2,2]),[1.0_wp,1.0_wp]), 0.0_wp, 0.0_wp)
        call check('identical', area_of(reshape([0.1_wp,0.2_wp, 0.1_wp,0.2_wp],[2,2]),[1.0_wp,1.0_wp]), pi, 1.0e-15_wp)
        call check('contained', area_of(reshape([0.0_wp,0.0_wp, 0.2_wp,0.1_wp],[2,2]),[1.0_wp,0.5_wp]), &
                   pi*0.25_wp, 1.0e-15_wp)
        d = 1.3_wp
        expected = 2.0_wp*acos(d/2.0_wp) - (d/2.0_wp)*sqrt(4.0_wp-d*d)
        call check('lens', area_of(reshape([0.0_wp,0.0_wp, d,0.0_wp],[2,2]),[1.0_wp,1.0_wp]), expected, 1.0e-15_wp)
        call check('lens, tiny', area_of(reshape([0.0_wp,0.0_wp, 1.999999_wp,0.0_wp],[2,2]),[1.0_wp,1.0_wp]), &
                   lens(1.999999_wp), 1.0e-17_wp)
        c(:,1:3) = reshape([0.0_wp,0.0_wp, 1.0_wp,0.0_wp, 0.5_wp,sqrt(0.75_wp)],[2,3])
        call check('Reuleaux triangle', area_of(c(:,1:3),[1.0_wp,1.0_wp,1.0_wp]), (pi-sqrt(3.0_wp))/2.0_wp, 1.0e-15_wp)
        c(:,1:3) = 1.9_wp * c(:,1:3)
        call check('pairwise overlaps, no common one', area_of(c(:,1:3),[1.0_wp,1.0_wp,1.0_wp]), 0.0_wp, 0.0_wp)

        ! each topology, compared to quadrature
        call check_case('lens (quadrature)',       2, [0.0_wp,0.0_wp, 1.3_wp,0.4_wp],                 [1.0_wp,0.8_wp])
        call check_case('circular triangle',       3, [0.0_wp,0.0_wp, 1.0_wp,0.0_wp, 0.5_wp,0.9_wp],  [1.0_wp,0.9_wp,0.8_wp])
        call check_case('quadrilateral',           3, [-0.5_wp,0.0_wp, 0.5_wp,0.0_wp, 0.0_wp,0.0_wp], [1.0_wp,1.0_wp,0.7_wp])
        call check_case('reflex arc',              3, [0.0_wp,0.0_wp, 1.2_wp,0.0_wp, 0.6_wp,0.55_wp], [1.0_wp,1.0_wp,0.3_wp])
        call check_case('lens inside a disk',      3, [0.0_wp,0.0_wp, 0.5_wp,0.0_wp, 0.2_wp,0.0_wp],  [0.5_wp,0.5_wp,2.0_wp])
        call check_case('disk inside a lens',      3, [0.0_wp,0.0_wp, 0.5_wp,0.0_wp, 0.25_wp,0.0_wp], [0.6_wp,0.6_wp,0.1_wp])
        call check_case('four disks',              4, [0.0_wp,0.0_wp, 0.8_wp,0.1_wp, 0.4_wp,0.7_wp, 0.3_wp,-0.5_wp], &
                                                      [1.0_wp,0.9_wp,0.8_wp,1.1_wp])
        call check_case('five disks',              5, [0.0_wp,0.0_wp, 0.6_wp,0.0_wp, 0.3_wp,0.5_wp, 0.3_wp,-0.5_wp, &
                                                       0.3_wp,0.0_wp], [0.7_wp,0.7_wp,0.7_wp,0.7_wp,0.35_wp])
        call check_case('tiny overlap',            3, [0.0_wp,0.0_wp, 1.99_wp,0.0_wp, 1.0_wp,0.05_wp], [1.0_wp,1.0_wp,0.5_wp])

        ! the order of the disks doesn't matter
        c(:,1:3) = reshape([0.0_wp,0.0_wp, 1.2_wp,0.0_wp, 0.6_wp,0.55_wp],[2,3])
        r(1:3)   = [1.0_wp,1.0_wp,0.3_wp]
        call check('order', area_of(c(:,[3,1,2]),r([3,1,2])), area_of(c(:,1:3),r(1:3)), 1.0e-15_wp)

        ! random disks
        n_nonzero = 0
        do i = 1, 300
            n = 2 + mod(i,4)
            c(1,1:n) = [(random_in(-1.0_wp,1.0_wp), j=1,n)]
            c(2,1:n) = [(random_in(-1.0_wp,1.0_wp), j=1,n)]
            r(1:n)   = [(random_in(0.4_wp,1.6_wp), j=1,n)]
            area = area_of(c(:,1:n),r(1:n))
            if (area>0.0_wp) n_nonzero = n_nonzero + 1
            write(name,'(A,I0,A,I0,A)') 'random ', i, ' (', n, ' disks)'
            call check(trim(name)//': area', area, quad_intersection(c(:,1:n),r(1:n)), 1.0e-10_wp)
            if (n==2) call check(trim(name)//': lens', area, lens2(norm2(c(:,2)-c(:,1)),r(1),r(2)), 1.0e-14_wp)
            if (.not. near_degenerate(c(:,1:n),r(1:n))) &
                call check_gradient(trim(name), c(:,1:n), r(1:n))
        end do
        call check_true('random: most are not empty', n_nonzero > 200)

    end subroutine disk_tests

    real(wp) function area_of(c,r)
        real(wp),dimension(:,:),intent(in) :: c
        real(wp),dimension(:),intent(in) :: r
        call disk_intersection_area(c,r,area_of)
    end function area_of

    pure real(wp) function lens2(d,r1,r2)
        !! area of the intersection of two disks, `d` apart
        real(wp),intent(in) :: d, r1, r2
        if (d >= r1+r2) then
            lens2 = 0.0_wp
        else if (d <= abs(r1-r2)) then
            lens2 = pi*min(r1,r2)**2
        else
            lens2 = r1**2*acos((d*d+r1*r1-r2*r2)/(2.0_wp*d*r1)) + r2**2*acos((d*d+r2*r2-r1*r1)/(2.0_wp*d*r2)) - &
                    0.5_wp*sqrt((-d+r1+r2)*(d+r1-r2)*(d-r1+r2)*(d+r1+r2))
        end if
    end function lens2

    pure real(wp) function lens(d)
        !! area of the lens of two unit disks, `d` apart
        real(wp),intent(in) :: d
        real(wp) :: x
        x = 2.0_wp*atan2(sqrt((2.0_wp-d)*(2.0_wp+d)), d) ! central angle of each segment
        lens = x - sin(x)
    end function lens

    subroutine check_case(name, n, c, r)
        !! area compared to quadrature, and gradient to finite differences
        character(len=*),intent(in) :: name
        integer,intent(in) :: n
        real(wp),dimension(2*n),intent(in) :: c
        real(wp),dimension(n),intent(in) :: r
        real(wp),dimension(2,n) :: cc
        real(wp) :: area
        cc = reshape(c,[2,n])
        area = area_of(cc,r)
        call check_true(name//': not empty', area > 0.0_wp)
        call check(name//': area', area, quad_intersection(cc,r), 1.0e-11_wp)
        call check_gradient(name, cc, r)
    end subroutine check_case

    subroutine check_gradient(name, c, r)
        !! derivatives of the area compared to finite differences
        character(len=*),intent(in) :: name
        real(wp),dimension(:,:),intent(in) :: c
        real(wp),dimension(:),intent(in) :: r
        real(wp),parameter :: h = 1.0e-4_wp
        real(wp),dimension(2,size(r)) :: dadc, dadc_fd, cp
        real(wp),dimension(size(r)) :: dadr, dadr_fd, rp
        real(wp) :: area, ap, am
        integer :: i, j, k
        call disk_intersection_area(c,r,area,dadc,dadr)
        dadc_fd = 0.0_wp
        dadr_fd = 0.0_wp
        do i = 1, size(r)
            do k = 1, 3
                do j = 1, 2
                    cp = c; cp(j,i) = c(j,i) + k*h; ap = area_of(cp,r)
                    cp = c; cp(j,i) = c(j,i) - k*h; am = area_of(cp,r)
                    dadc_fd(j,i) = dadc_fd(j,i) + coeffs(k)*(ap-am)/h
                end do
                rp = r; rp(i) = r(i) + k*h; ap = area_of(c,rp)
                rp = r; rp(i) = r(i) - k*h; am = area_of(c,rp)
                dadr_fd(i) = dadr_fd(i) + coeffs(k)*(ap-am)/h
            end do
        end do
        call check(name//': d(area)/dc', maxval(abs(dadc-dadc_fd)), 0.0_wp, 1.0e-9_wp)
        call check(name//': d(area)/dr', maxval(abs(dadr-dadr_fd)), 0.0_wp, 1.0e-9_wp)
    end subroutine check_gradient

    logical function near_degenerate(c,r)
        !! true if the disks are near a change in topology
        !! (where the finite differences aren't accurate)
        real(wp),dimension(:,:),intent(in) :: c
        real(wp),dimension(:),intent(in) :: r
        real(wp),parameter :: tol = 1.0e-2_wp
        real(wp),dimension(2,2) :: p
        real(wp) :: d
        integer :: i, j, k, l
        near_degenerate = .false.
        do i = 1, size(r)
            do j = 1, size(r)
                if (i==j) cycle
                d = norm2(c(:,j)-c(:,i))
                if (abs(d-(r(i)+r(j)))<tol .or. abs(d-abs(r(i)-r(j)))<tol) near_degenerate = .true.
                if (crossings(c(:,i),r(i),c(:,j),r(j),p)) then
                    do k = 1, size(r)
                        if (k==i .or. k==j) cycle
                        do l = 1, 2
                            if (abs(norm2(p(:,l)-c(:,k))-r(k))<tol) near_degenerate = .true.
                        end do
                    end do
                end if
            end do
        end do
    end function near_degenerate

    logical function crossings(c1,r1,c2,r2,p)
        !! the crossing points of two circles (if they cross)
        real(wp),dimension(2),intent(in) :: c1, c2
        real(wp),intent(in) :: r1, r2
        real(wp),dimension(2,2),intent(out) :: p
        real(wp),dimension(2) :: e
        real(wp) :: d, a, h
        p = 0.0_wp
        d = norm2(c2-c1)
        crossings = d < r1+r2 .and. d > abs(r1-r2)
        if (.not. crossings) return
        e = (c2-c1)/d
        a = (d*d + r1*r1 - r2*r2) / (2.0_wp*d)
        h = sqrt(max(0.0_wp, r1*r1 - a*a))
        p(:,1) = c1 + a*e + h*[-e(2),e(1)]
        p(:,2) = c1 + a*e - h*[-e(2),e(1)]
    end function crossings

!*****************************************************************************************
!  quadrature of the chord length along vertical lines.
!  the panels are split at the ends of the disks and at all the crossings,
!  and the substitution x = a + (b-a)*(1-cos(t))/2 removes the square root
!  singularities at the ends of the panels.

    real(wp) function quad_intersection(c,r)
        !! area of the intersection of the disks
        real(wp),dimension(:,:),intent(in) :: c
        real(wp),dimension(:),intent(in) :: r
        quad_intersection = quad(c,r,.false.)
    end function quad_intersection

    real(wp) function quad_union_in_first(c,r)
        !! area of the part of the first disk covered by the union of the others
        real(wp),dimension(:,:),intent(in) :: c
        real(wp),dimension(:),intent(in) :: r
        quad_union_in_first = quad(c,r,.true.)
    end function quad_union_in_first

    real(wp) function quad(c,r,union)
        real(wp),dimension(:,:),intent(in) :: c
        real(wp),dimension(:),intent(in) :: r
        logical,intent(in) :: union
        integer,parameter :: n_simpson = 3200 !! intervals per panel (even)
        real(wp),dimension(:),allocatable :: xb
        real(wp),dimension(2,2) :: p
        real(wp) :: xlo, xhi, a, b, t, w, dt
        integer :: i, j, k, n
        n = size(r)
        if (union) then
            xlo = c(1,1) - r(1)
            xhi = c(1,1) + r(1)
        else
            xlo = maxval(c(1,:)-r)
            xhi = minval(c(1,:)+r)
        end if
        quad = 0.0_wp
        if (xhi <= xlo) return
        xb = [xlo, xhi, c(1,:)-r, c(1,:)+r]
        do i = 1, n-1
            do j = i+1, n
                if (crossings(c(:,i),r(i),c(:,j),r(j),p)) xb = [xb, p(1,:)]
            end do
        end do
        xb = pack(xb, xb>=xlo .and. xb<=xhi)
        call sort(xb)
        do i = 1, size(xb)-1
            a = xb(i)
            b = xb(i+1)
            if (b <= a) cycle
            dt = pi / n_simpson
            do k = 0, n_simpson
                t = k*dt
                w = merge(1.0_wp, merge(4.0_wp,2.0_wp,mod(k,2)==1), k==0 .or. k==n_simpson)
                quad = quad + w * dt/3.0_wp * chord(a + (b-a)*(1.0_wp-cos(t))/2.0_wp) * (b-a)/2.0_wp*sin(t)
            end do
        end do

    contains

        real(wp) function chord(x)
            !! length of the intersection (or of the union in the first disk) along `x`
            real(wp),intent(in) :: x
            real(wp),dimension(size(r)) :: lo, hi
            real(wp) :: s, top
            integer :: k, m
            integer,dimension(size(r)) :: order
            do k = 1, n
                s = r(k)**2 - (x-c(1,k))**2
                if (s <= 0.0_wp) then
                    lo(k) = 1.0e10_wp; hi(k) = -1.0e10_wp ! empty
                else
                    lo(k) = c(2,k) - sqrt(s)
                    hi(k) = c(2,k) + sqrt(s)
                end if
            end do
            if (.not. union) then
                chord = max(0.0_wp, minval(hi) - maxval(lo))
            else
                ! clip the others to the first, then the length of the union of the intervals
                lo(2:) = max(lo(2:),lo(1))
                hi(2:) = min(hi(2:),hi(1))
                order(1:n-1) = [(k, k=2,n)]
                do k = 2, n-1 ! sort by the lower end
                    m = k
                    do while (m>1)
                        if (lo(order(m-1)) <= lo(order(m))) exit
                        order([m-1,m]) = order([m,m-1])
                        m = m - 1
                    end do
                end do
                chord = 0.0_wp
                top = -1.0e10_wp
                do k = 1, n-1
                    m = order(k)
                    if (hi(m) <= lo(m)) cycle
                    if (hi(m) > top) then
                        chord = chord + hi(m) - max(lo(m),top)
                        top = hi(m)
                    end if
                end do
            end if
        end function chord

    end function quad

    subroutine sort(x)
        real(wp),dimension(:),intent(inout) :: x
        integer :: i, j
        real(wp) :: t
        do i = 2, size(x)
            t = x(i)
            j = i - 1
            do while (j >= 1)
                if (x(j) <= t) exit
                x(j+1) = x(j)
                j = j - 1
            end do
            x(j+1) = t
        end do
    end subroutine sort

!*****************************************************************************************
!  solar fraction

    subroutine single_body_tests()

        !! with one body, [[solar_fraction_multi]] is the same as [[solar_fraction_alt]]

        real(wp),dimension(3) :: s_hat, e1
        real(wp) :: rho_s

        s_hat = unit([1.0_wp, 2.0_wp, -0.5_wp])
        e1    = unit(cross(s_hat,[0.3_wp,-0.1_wp,0.8_wp]))
        rho_s = asin(rs/au)

        ! far from the body (the small angle series are used)
        call compare('penumbra',        1.0e6_wp, 6378.0_wp,  0.0060_wp, 'partial eclipse')
        call compare('penumbra, edge',  1.0e6_wp, 6378.0_wp,  0.0109_wp, 'partial eclipse')
        call compare('antumbra',        4.0e5_wp, 1737.4_wp,  0.0001_wp, 'partial eclipse')
        call compare('antumbra, center',4.0e5_wp, 1737.4_wp,  0.0_wp,    'partial eclipse')
        call compare('umbra',           1.0e6_wp, 6378.0_wp,  0.001_wp,  'umbra')
        call compare('full sun',        1.0e6_wp, 6378.0_wp,  0.012_wp,  'full sunlight')
        ! near the body
        call compare('penumbra, near',  3.0e4_wp, 6378.0_wp,  asin(6378.0_wp/3.0e4_wp)+0.002_wp, 'partial eclipse')
        call compare('penumbra, LEO',   9468.0_wp, 6378.0_wp, asin(6378.0_wp/9468.0_wp)+0.003_wp, 'partial eclipse')
        call compare('penumbra, LEO, center covered', 9468.0_wp, 6378.0_wp, asin(6378.0_wp/9468.0_wp)-0.0007_wp, &
                     'partial eclipse')
        call compare('umbra, near',     3.0e4_wp, 6378.0_wp,  0.1_wp,    'umbra')

        call special_cases()

    contains

        subroutine compare(name, dist, rp, angle, info_expected)
            !! spacecraft at the origin, the body at `angle` from the Sun
            character(len=*),intent(in) :: name
            real(wp),intent(in) :: dist, rp, angle
            character(len=*),intent(in) :: info_expected
            real(wp),dimension(3) :: d_s, d_p, grad, grad_alt
            real(wp) :: f, f_alt, theta
            character(len=:),allocatable :: info
            d_s = au*s_hat
            call axis_angle_rotation(dist*s_hat, e1, angle, d_p)
            call solar_fraction_alt(d_s, rs, d_p, rp, f_alt, grad=grad_alt)
            call solar_fraction_multi(d_s, rs, reshape(d_p,[3,1]), [rp], f, info, grad)
            call check('one body, '//name//': fraction', f, f_alt, 1.0e-13_wp)
            call check('one body, '//name//': gradient', norm2(grad-grad_alt), 0.0_wp, &
                       1.0e-9_wp*norm2(grad_alt) + 1.0e-20_wp)
            call check_true('one body, '//name//': info ('//info//')', info==info_expected)
            theta = angle_between_vectors(d_s, d_p)
            call check('one body, '//name//': quadrature', f, 1.0_wp - quad_union_in_first(&
                       reshape([0.0_wp,0.0_wp,theta,0.0_wp],[2,2]),[rho_s,asin(rp/dist)])/(pi*rho_s**2), 1.0e-13_wp)
            if (f>0.0_wp .and. f<1.0_wp) call check_gradient_fd(name, d_s, reshape(d_p,[3,1]), [rp])
        end subroutine compare

        subroutine special_cases()
            real(wp),dimension(3) :: d_s, d_p, grad
            real(wp) :: f
            character(len=:),allocatable :: info
            d_s = au*s_hat
            ! spacecraft inside the Sun
            call solar_fraction_multi(0.1_wp*rs*s_hat, rs, reshape(0.5_wp*rs*s_hat,[3,1]), [rs], f, info, grad)
            call check_true('inside Sun', f==1.0_wp .and. all(grad==0.0_wp) .and. info=='inside Sun')
            ! spacecraft inside a body
            d_p = 1000.0_wp*(e1 + s_hat) ! [on the night side of the body]
            call solar_fraction_multi(d_s, rs, reshape(d_p,[3,1]), [6378.0_wp], f, info, grad)
            call check_true('inside Planet', f==0.0_wp .and. all(grad==0.0_wp) .and. info=='inside Planet')
            ! the body is behind the spacecraft (sunny side)
            call solar_fraction_multi(d_s, rs, reshape(-1.0e6_wp*s_hat,[3,1]), [6378.0_wp], f, info, grad)
            call check_true('sunny side', f==1.0_wp .and. all(grad==0.0_wp))
            ! no bodies
            call solar_fraction_multi(d_s, rs, reshape([real(wp)::],[3,0]), [real(wp)::], f, info, grad)
            call check_true('no bodies', f==1.0_wp .and. all(grad==0.0_wp) .and. info=='full sunlight')
        end subroutine special_cases

    end subroutine single_body_tests

    subroutine multi_body_tests()

        real(wp),dimension(3) :: s_hat, e1, e2
        real(wp),dimension(3,3) :: d_p
        real(wp),dimension(3) :: rp, d_s, grad, grad1, grad2
        real(wp) :: f, f1, f2, rho_s
        character(len=:),allocatable :: info

        s_hat = unit([1.0_wp, 2.0_wp, -0.5_wp])
        e1    = unit(cross(s_hat,[0.3_wp,-0.1_wp,0.8_wp]))
        e2    = cross(s_hat,e1)
        d_s   = au*s_hat
        rho_s = asin(rs/au)

        ! two bodies that overlap each other on the Sun
        call place(1, 1.0e6_wp, 0.0030_wp, 0.004_wp, 0.0_wp)
        call place(2, 4.0e5_wp, 0.0035_wp, 0.004_wp, pi/3.0_wp)
        call compare_quad('two bodies, overlapping', 2, 'partial eclipse')
        call solar_fraction_alt(d_s, rs, d_p(:,1), rp(1), f1)
        call solar_fraction_alt(d_s, rs, d_p(:,2), rp(2), f2)
        call solar_fraction_multi(d_s, rs, d_p(:,1:2), rp(1:2), f)
        call check_true('two bodies, overlapping: not the product', f > f1*f2 + 1.0e-3_wp)

        ! two bodies on opposite sides of the Sun: the eclipsed areas add
        call place(1, 1.0e6_wp, 0.0020_wp, 0.004_wp, 0.0_wp)
        call place(2, 4.0e5_wp, 0.0020_wp, 0.004_wp, pi)
        call solar_fraction_alt(d_s, rs, d_p(:,1), rp(1), f1, grad=grad1)
        call solar_fraction_alt(d_s, rs, d_p(:,2), rp(2), f2, grad=grad2)
        call solar_fraction_multi(d_s, rs, d_p(:,1:2), rp(1:2), f, info, grad)
        call check('two bodies, separate: fraction', f, f1+f2-1.0_wp, 1.0e-13_wp)
        call check('two bodies, separate: gradient', norm2(grad-(grad1+grad2)), 0.0_wp, 1.0e-9_wp*norm2(grad))
        call compare_quad('two bodies, separate', 2, 'partial eclipse')

        ! one body covers the other
        call place(1, 1.0e6_wp, 0.0040_wp, 0.004_wp, 0.0_wp)
        call place(2, 4.0e5_wp, 0.0010_wp, 0.005_wp, 0.1_wp)
        call solar_fraction_alt(d_s, rs, d_p(:,1), rp(1), f1, grad=grad1)
        call solar_fraction_multi(d_s, rs, d_p(:,1:2), rp(1:2), f, grad=grad)
        call check('one body covers the other: fraction', f, f1, 1.0e-13_wp)
        call check('one body covers the other: gradient', norm2(grad-grad1), 0.0_wp, 1.0e-9_wp*norm2(grad))

        ! three bodies
        call place(1, 1.0e6_wp, 0.0030_wp, 0.004_wp, 0.0_wp)
        call place(2, 4.0e5_wp, 0.0035_wp, 0.004_wp, pi/3.0_wp)
        call place(3, 2.0e6_wp, 0.0025_wp, 0.003_wp, 1.5_wp)
        call compare_quad('three bodies', 3, 'partial eclipse')

        ! three bodies, one doesn't overlap the Sun and one is behind the spacecraft
        call place(3, 2.0e6_wp, 0.0025_wp, 0.010_wp, 1.5_wp)
        call compare_quad('three bodies, one not overlapping', 3, 'partial eclipse')
        d_p(:,3) = -d_p(:,3)
        call compare_quad('three bodies, one behind', 3, 'partial eclipse')

        ! one body totally eclipses the Sun
        call place(1, 1.0e6_wp, 0.0060_wp, 0.001_wp, 0.0_wp)
        call place(2, 4.0e5_wp, 0.0035_wp, 0.004_wp, pi/3.0_wp)
        call solar_fraction_multi(d_s, rs, d_p(:,1:2), rp(1:2), f, info, grad)
        call check_true('total eclipse, two bodies', f==0.0_wp .and. info=='umbra' .and. &
                        norm2(grad) < 1.0e-15_wp/rs)

        ! near the Earth, with the Moon
        call place(1, 3.0e4_wp, 0.2_wp, 0.2_wp+0.002_wp, 0.0_wp)
        call place(2, 3.844e5_wp, 0.0045_wp, 0.003_wp, pi/2.0_wp)
        call compare_quad('near the Earth, with the Moon', 2, 'partial eclipse')

    contains

        subroutine place(i, dist, rho, angle, azimuth)
            !! put body `i` at `dist` from the spacecraft (at the origin),
            !! `angle` from the Sun, in the direction `azimuth` around the Sun.
            !! Its radius is set so its angular radius is `rho`.
            integer,intent(in) :: i
            real(wp),intent(in) :: dist, rho, angle, azimuth
            call axis_angle_rotation(dist*s_hat, cos(azimuth)*e1 + sin(azimuth)*e2, angle, d_p(:,i))
            rp(i) = dist*sin(rho)
        end subroutine place

        subroutine compare_quad(name, n, info_expected)
            !! compare the solar fraction to a quadrature of the union of the disks
            !! in the azimuthal equidistant projection, and check the gradient
            character(len=*),intent(in) :: name
            integer,intent(in) :: n
            character(len=*),intent(in) :: info_expected
            real(wp),dimension(2,n+1) :: c
            real(wp),dimension(n+1) :: r
            real(wp),dimension(3) :: u, grad
            real(wp) :: f, theta
            integer :: i
            character(len=:),allocatable :: info
            c(:,1) = 0.0_wp
            r(1) = rho_s
            do i = 1, n
                u = unit(d_p(:,i))
                if (dot_product(u,s_hat) < 0.0_wp) then ! behind the spacecraft: not included
                    c(:,i+1) = 10.0_wp; r(i+1) = 0.0_wp
                    cycle
                end if
                theta = atan2(norm2(cross(s_hat,u)), dot_product(s_hat,u))
                u = unit(u - dot_product(u,s_hat)*s_hat)
                c(:,i+1) = theta * [dot_product(u,e1), dot_product(u,e2)]
                r(i+1) = asin(rp(i)/norm2(d_p(:,i)))
            end do
            call solar_fraction_multi(d_s, rs, d_p(:,1:n), rp(1:n), f, info, grad)
            call check(name//': fraction', f, 1.0_wp - quad_union_in_first(c,r)/(pi*rho_s**2), 1.0e-13_wp)
            call check_true(name//': info ('//info//')', info==info_expected)
            call check_gradient_fd(name, d_s, d_p(:,1:n), rp(1:n))
        end subroutine compare_quad

    end subroutine multi_body_tests

    subroutine check_gradient_fd(name, d_s, d_p, rp)
        !! the gradient of [[solar_fraction_multi]] compared to finite differences
        !! (moving the spacecraft)
        character(len=*),intent(in) :: name
        real(wp),dimension(3),intent(in) :: d_s
        real(wp),dimension(:,:),intent(in) :: d_p
        real(wp),dimension(:),intent(in) :: rp
        real(wp),dimension(3) :: grad, grad_fd, dr
        real(wp) :: f, fp, fm, h
        integer :: i, k
        h = 1.0e-5_wp * minval(norm2(d_p,1))
        call solar_fraction_multi(d_s, rs, d_p, rp, f, grad=grad)
        grad_fd = 0.0_wp
        do i = 1, 3
            do k = 1, 3
                dr = 0.0_wp
                dr(i) = k*h
                call solar_fraction_multi(d_s-dr, rs, d_p-spread(dr,2,size(rp)), rp, fp)
                call solar_fraction_multi(d_s+dr, rs, d_p+spread(dr,2,size(rp)), rp, fm)
                grad_fd(i) = grad_fd(i) + coeffs(k)*(fp-fm)/h
            end do
        end do
        call check_true(name//': gradient is not zero', norm2(grad) > 0.0_wp)
        call check(name//': gradient', norm2(grad-grad_fd)/norm2(grad), 0.0_wp, 1.0e-7_wp)
    end subroutine check_gradient_fd

!*****************************************************************************************
    end module eclipse_overlap_test_module
!*****************************************************************************************

!*****************************************************************************************
    program eclipse_overlap_test

    use eclipse_overlap_test_module

    implicit none

    call disk_tests()
    call single_body_tests()
    call multi_body_tests()

    if (n_failed > 0) then
        write(*,'(A,I0,A)') 'FAILED: ', n_failed, ' tests'
        error stop 1
    end if
    write(*,'(A)') 'All tests passed'

    end program eclipse_overlap_test
!*****************************************************************************************
