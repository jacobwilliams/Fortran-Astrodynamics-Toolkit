!*****************************************************************************************
!>
!  Unit tests for the general math routines:
!  [[vector_module]], [[matrix_module]], [[math_module]], [[geometry_module]],
!  [[newton_module]], [[string_module]], [[eispack_module]], and [[minpack_module]].

program math_tests

    use fortran_astrodynamics_toolkit, wp => fat_wp
    use newton_module, only: newton, newton_bounded

    implicit none

    integer :: n_print = 0   !! number of calls to the minpack functions with `iflag=0`
    integer :: max_calls = 0 !! used to stop the minpack solvers (not used if zero)
    integer :: n_calls = 0   !! number of minpack function calls

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' math_tests'
    write(*,*) '---------------'
    write(*,*) ''

    call test_vector()
    call test_fill_vector()
    call test_matrix()
    call test_math()
    call test_geometry()
    call test_geometry_sphere()
    call test_geometry_sphere_random()
    call test_newton()
    call test_string()
    call test_eispack()
    call test_hybrd()
    call test_hybrj()
    call test_minpack_errors()

    write(*,*) ''
    write(*,*) 'all math_tests passed'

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
        error stop 'math_tests failed'
    end if

    end subroutine check
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compare two vectors.

    subroutine compare(name,actual,expected,tol)

    character(len=*),intent(in) :: name
    real(wp),dimension(:),intent(in) :: actual
    real(wp),dimension(:),intent(in) :: expected
    real(wp),intent(in) :: tol !! absolute tolerance

    if (.not. all(abs(actual-expected)<=tol)) then ! so that it also fails for a NaN
        write(*,*) 'FAILED: ', name
        write(*,*) '  actual   = ', actual
        write(*,*) '  expected = ', expected
        write(*,*) '  error    = ', actual - expected
        error stop 'math_tests failed'
    end if

    end subroutine compare
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compare two matrices.

    subroutine compare_matrix(name,actual,expected,tol)

    character(len=*),intent(in) :: name
    real(wp),dimension(:,:),intent(in) :: actual
    real(wp),dimension(:,:),intent(in) :: expected
    real(wp),intent(in) :: tol !! absolute tolerance

    integer :: i

    do i = 1, size(expected,2)
        call compare(name,actual(:,i),expected(:,i),tol)
    end do

    end subroutine compare_matrix
!*****************************************************************************************

!*****************************************************************************************
!>
!  An identity matrix.

    pure function identity(n) result(a)

    integer,intent(in) :: n
    real(wp),dimension(n,n) :: a

    integer :: i

    a = 0.0_wp
    do i = 1, n
        a(i,i) = 1.0_wp
    end do

    end function identity
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[vector_module]].

    subroutine test_vector()

    real(wp),parameter :: tol = 1.0e-14_wp
    real(wp),parameter :: h = 1.0e-5_wp !! for finite differences
    real(wp),dimension(3),parameter :: a = [1.0_wp,-2.0_wp,3.0_wp]
    real(wp),dimension(3),parameter :: b = [0.5_wp,4.0_wp,-1.0_wp]
    real(wp),dimension(3),parameter :: c = [2.0_wp,1.0_wp,0.3_wp]
    real(wp),dimension(3),parameter :: zeros = 0.0_wp

    real(wp),dimension(3) :: p,v
    real(wp),dimension(3,3) :: rot
    real(wp) :: r,alpha,beta,ang
    integer :: axis,i,j

    ! box product is the determinant, and it is cyclic:
    call compare('box_product',[box_product(a,b,c)],&
                 [matrix_determinant(3,reshape([a,b,c],[3,3]))],1.0e-13_wp)
    call compare('box_product: cyclic',[box_product(b,c,a)],[box_product(a,b,c)],1.0e-13_wp)
    call compare('box_product: coplanar',[box_product(a,b,a+b)],[0.0_wp],1.0e-13_wp)

    ! projections:
    p = vector_projection(a,b)
    call compare('vector_projection: direction',cross(p,b),zeros,tol)
    call compare('vector_projection: residual',[dot_product(a-p,b)],[0.0_wp],tol)
    call compare('vector_projection: zero vector',vector_projection(a,zeros),zeros,0.0_wp)
    call vector_projection_on_plane(a,b,v)
    call compare('vector_projection_on_plane',v+p,a,tol)
    call compare('vector_projection_on_plane: in plane',[dot_product(v,b)],[0.0_wp],tol)

    ! spherical coordinates:
    call cartesian_to_spherical([1.0_wp,1.0_wp,sqrt(2.0_wp)],r,alpha,beta)
    call compare('cartesian_to_spherical',[r,alpha,beta],[2.0_wp,pi/4.0_wp,pi/4.0_wp],tol)
    do i = -3, 3
        do j = -1, 1
            call cartesian_to_spherical(spherical_to_cartesian(3.0_wp,1.0_wp*i,1.0_wp*j),r,alpha,beta)
            call compare('spherical round trip',[r,alpha,beta],[3.0_wp,1.0_wp*i,1.0_wp*j],tol)
        end do
    end do
    call cartesian_to_spherical([0.0_wp,0.0_wp,-2.0_wp],r,alpha,beta)
    call compare('cartesian_to_spherical: pole',[r,alpha,beta],[2.0_wp,0.0_wp,-halfpi],tol)
    call cartesian_to_spherical(zeros,r,alpha,beta)
    call compare('cartesian_to_spherical: zero',[r,alpha,beta],zeros,0.0_wp)

    ! unit vectors:
    call compare('unit: zero vector',unit(zeros),zeros,0.0_wp)
    call compare('uhat_dot: zero vector',uhat_dot(zeros,a),zeros,0.0_wp)
    call compare('uhat_dot',uhat_dot(a,b),(unit(a+h*b)-unit(a-h*b))/(2.0_wp*h),1.0e-9_wp)

    call compare('angle_between_vectors',[angle_between_vectors(x_unit,x_unit+y_unit), &
                                          angle_between_vectors(x_unit,-x_unit),&
                                          angle_between_vectors(a,a)],&
                 [pi/4.0_wp,pi,0.0_wp],tol)

    call compare_matrix('outer_product',outer_product(a,b(1:2)),reshape([a*b(1),a*b(2)],[3,2]),0.0_wp)
    call compare('cross_matrix',matmul(cross_matrix(a),b),cross(a,b),tol)

    ! rotation matrices:
    ang = 0.7_wp
    do axis = x_axis, z_axis
        rot = rotation_matrix(axis,ang)
        call compare_matrix('rotation_matrix: orthogonal',matmul(rot,transpose(rot)),identity(3),tol)
        v = 0.0_wp
        v(axis) = 1.0_wp
        call compare('rotation_matrix: axis',matmul(rot,v),v,tol)
        ! this is a rotation of the frame, so it is in the opposite direction:
        call axis_angle_rotation_to_rotation_matrix(v,-ang,rot)
        call compare_matrix('rotation_matrix',rotation_matrix(axis,ang),rot,tol)
        call axis_angle_rotation(a,v,-ang,p)
        call compare('axis_angle_rotation',p,matmul(rot,a),tol)
        call compare_matrix('rotation_matrix_dot',rotation_matrix_dot(axis,ang,3.0_wp),&
                (rotation_matrix(axis,ang+3.0_wp*h)-rotation_matrix(axis,ang-3.0_wp*h))/(2.0_wp*h),1.0e-8_wp)
    end do

    ! invalid axis:
    rot = 0.0_wp
    call compare_matrix('rotation_matrix: invalid axis',rotation_matrix(4,ang),rot,0.0_wp)
    call compare_matrix('rotation_matrix_dot: invalid axis',rotation_matrix_dot(0,ang,1.0_wp),rot,0.0_wp)

    end subroutine test_vector
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for the `fill_vector` and `extract_vector` routines in [[vector_module]].

    subroutine test_fill_vector()

    real(wp),dimension(6) :: x
    real(wp),dimension(2) :: v2
    real(wp),dimension(3) :: v3
    real(wp) :: s
    character(len=5),dimension(4) :: names
    integer :: i

    x = -1.0_wp
    i = 0
    call fill_vector(x,[1.0_wp,2.0_wp],i)
    call check(i==2,'fill_vector: index')
    call fill_vector(x,3.0_wp,i)
    call check(i==3,'fill_vector: index')
    call fill_vector(x,[4.0_wp,5.0_wp],i)
    call check(i==5,'fill_vector: index')
    call compare('fill_vector',x,[1.0_wp,2.0_wp,3.0_wp,4.0_wp,5.0_wp,-1.0_wp],0.0_wp)

    i = 0
    call extract_vector(v2,x,i)
    call extract_vector(s,x,i)
    call extract_vector(v3,x,i)
    call check(i==6,'extract_vector: index')
    call compare('extract_vector',[v2,s,v3],x,0.0_wp)

    names = 'none'
    i = 0
    call fill_vector(names,'x',i)
    call fill_vector(names,['yy ','zzz'],i)
    call check(i==3,'fill_vector: character index')
    call check(all(names==['x   ','yy  ','zzz ','none']),'fill_vector: character')

    end subroutine test_fill_vector
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[matrix_module]].

    subroutine test_matrix()

    real(wp),dimension(4,4) :: a,c
    real(wp),dimension(2,3) :: b,b2
    integer :: i,iunit

    a = transpose(reshape([ 2.0_wp, -1.0_wp,  0.5_wp, 3.0_wp, &
                            1.0_wp,  4.0_wp, -2.0_wp, 0.0_wp, &
                            0.0_wp,  1.5_wp,  1.0_wp, 2.0_wp, &
                           -3.0_wp,  2.0_wp,  1.0_wp, 1.0_wp], [4,4]))

    ! Laplace expansion: A * adj(A) = det(A) * I
    c = matrix_cofactor(4,a)
    call compare_matrix('matrix_cofactor',matmul(a,transpose(c)),&
                        matrix_determinant(4,a)*identity(4),1.0e-12_wp)
    ! for a known inverse:
    call compare_matrix('matrix_cofactor: 2x2',&
                        matrix_cofactor(2,reshape([1.0_wp,2.0_wp,3.0_wp,4.0_wp],[2,2])),&
                        reshape([4.0_wp,-3.0_wp,-2.0_wp,1.0_wp],[2,2]),0.0_wp)
    call compare_matrix('matrix_cofactor: 1x1',matrix_cofactor(1,reshape([5.0_wp],[1,1])),&
                        reshape([1.0_wp],[1,1]),0.0_wp)

    call compare('matrix_determinant: product',[matrix_determinant(4,matmul(a,a))],&
                 [matrix_determinant(4,a)**2],1.0e-9_wp)
    call compare('matrix_trace',[matrix_trace(4,a)],[8.0_wp],1.0e-14_wp)

    ! print to a file and read it back:
    b = reshape([(1.0_wp/i, i=1,6)],[2,3])
    open(newunit=iunit,status='scratch',action='readwrite')
    call print_matrix(b,iunit)
    rewind(iunit)
    do i = 1, 2
        read(iunit,*) b2(i,:)
    end do
    close(iunit)
    call compare_matrix('print_matrix',b2,b,1.0e-14_wp)
    call print_matrix(b) ! to the console

    end subroutine test_matrix
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[math_module]].

    subroutine test_math()

    integer :: i

    call compare('magnitude',magnitude([1234.56_wp,-999.99_wp,1.456e-4_wp,7.0_wp]),&
                             [1000.0_wp,900.0_wp,1.0e-4_wp,7.0_wp],1.0e-12_wp)
    call compare('magnitude: mina',[magnitude(0.012_wp,1.0_wp),magnitude(25.0_wp,1.0_wp)],&
                                   [1.0_wp,20.0_wp],1.0e-14_wp)
    call compare('magnitude: zero',[magnitude(0.0_wp),magnitude(0.0_wp,0.1_wp)],[1.0_wp,0.1_wp],0.0_wp)

    call compare('cube_root',cube_root([27.0_wp,-8.0_wp,0.0_wp]),[3.0_wp,-2.0_wp,0.0_wp],1.0e-14_wp)

    do i = -5, 5
        call compare('wrap_angle',wrap_angle([3.0_wp,-3.0_wp,0.0_wp]+i*twopi),&
                                  [3.0_wp,-3.0_wp,0.0_wp],1.0e-13_wp)
    end do

    end subroutine test_math
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[geometry_module]].

    subroutine test_geometry()

    real(wp),parameter :: tol = 1.0e-14_wp

    ! unit square (clockwise):
    integer,parameter :: n = 4
    real(wp),dimension(n),parameter :: x = [0.0_wp, 0.0_wp, 1.0_wp, 1.0_wp]
    real(wp),dimension(n),parameter :: y = [0.0_wp, 1.0_wp, 1.0_wp, 0.0_wp]

    real(wp),dimension(3),parameter :: p1 = [1.0_wp,1.0_wp,1.0_wp]
    real(wp),dimension(3),parameter :: p2 = [4.0_wp,1.0_wp,1.0_wp]

    integer :: l,m

    call geometry_unit_test()

    ! the square, using both directions, and either open or closed:
    call check_path(0.6_wp, 0.6_wp, x,y, 1, -1, 0.4_wp)
    call check_path(0.6_wp, 0.6_wp, x(n:1:-1),y(n:1:-1), 1, 1, 0.4_wp)
    call check_path(0.1_wp, 0.5_wp, [x,x(1)],[y,y(1)], 1, -1, 0.1_wp)
    call check_path(1.5_wp, 0.5_wp, x,y, -1, 0, -0.5_wp)
    call check_path(1.5_wp, 0.5_wp, [x,x(1)],[y,y(1)], -1, 0, -0.5_wp)
    call check_path(4.0_wp, 5.0_wp, x,y, -1, 0, -5.0_wp)
    call check_path(-2.0_wp,0.5_wp, x,y, -1, 0, -2.0_wp)

    ! on the path:
    call check_path(0.0_wp, 0.0_wp, x,y, 0, 0, 0.0_wp) ! first vertex
    call check_path(1.0_wp, 1.0_wp, x,y, 0, 0, 0.0_wp) ! another vertex
    call check_path(0.0_wp, 0.5_wp, x,y, 0, 0, 0.0_wp) ! an edge
    call check_path(0.5_wp, 0.0_wp, x,y, 0, 0, 0.0_wp) ! the edge that closes the path

    ! the closest point is on the segment that closes the path:
    call check_path(0.5_wp,-1.0_wp, x,y, -1, 0, -1.0_wp)

    ! go around twice:
    call check_path(0.5_wp, 0.5_wp, [x,x],[y,y], 1, -2, 0.5_wp)

    ! only one point:
    call check_path(3.0_wp, 4.0_wp, [0.0_wp],[0.0_wp], -1, 0, -5.0_wp)
    call check_path(3.0_wp, 4.0_wp, [3.0_wp],[4.0_wp],  0, 0,  0.0_wp)

    call locpt(0.5_wp,0.5_wp,x,y,n,l,m)
    call check(l==1 .and. m==-1,'locpt')

    ! lines and line segments:
    call compare('distance_from_point_to_line', &
                 [distance_from_point_to_line(p1,p2,[2.0_wp,4.0_wp,5.0_wp]), &
                  distance_from_point_to_line(p1,p2,[9.0_wp,4.0_wp,5.0_wp]), &
                  distance_from_point_to_line(p1,p2,[-7.0_wp,1.0_wp,1.0_wp]),&
                  distance_from_point_to_line(p1,p1,[1.0_wp,4.0_wp,5.0_wp])],&
                 [5.0_wp,5.0_wp,0.0_wp,5.0_wp],tol)
    call compare('distance_from_point_to_line_segment', &
                 [distance_from_point_to_line_segment(p1,p2,[2.0_wp,4.0_wp,5.0_wp]),  &
                  distance_from_point_to_line_segment(p1,p2,[16.0_wp,4.0_wp,5.0_wp]), &
                  distance_from_point_to_line_segment(p1,p2,[-7.0_wp,1.0_wp,1.0_wp]), &
                  distance_from_point_to_line_segment(p1,p1,[1.0_wp,4.0_wp,5.0_wp])], &
                 [5.0_wp,13.0_wp,8.0_wp,5.0_wp],tol)

    end subroutine test_geometry
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check the location of a point relative to a path.

    subroutine check_path(x0,y0,x,y,l,m,d)

    real(wp),intent(in) :: x0,y0
    real(wp),dimension(:),intent(in),contiguous :: x,y
    integer,intent(in) :: l,m    !! expected outputs from [[locpt]]
    real(wp),intent(in) :: d     !! expected distance (<0 if outside)

    integer :: l_actual,m_actual

    call locpt(x0,y0,x,y,size(x),l_actual,m_actual)
    write(*,'(A,2F6.2,2I4,F8.3)') 'path: ', x0, y0, l_actual, m_actual, &
                                  distance_from_point_to_path(x0,y0,x,y,size(x))
    call check(l_actual==l,'locpt: l')
    call check(m_actual==m,'locpt: m')
    call compare('distance_from_point_to_path',[distance_from_point_to_path(x0,y0,x,y,size(x))],[d],1.0e-14_wp)

    end subroutine check_path
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[locpt_sphere]] and [[distance_from_point_to_spherical_path]].

    subroutine test_geometry_sphere()

    real(wp),parameter :: r = 6378.0_wp !! radius of the sphere [km]

    ! boxes (counterclockwise) [deg]:
    real(wp),dimension(4),parameter :: lat = [-10.0_wp, -10.0_wp, 10.0_wp, 10.0_wp]
    real(wp),dimension(4),parameter :: lon = [-20.0_wp,  20.0_wp, 20.0_wp,-20.0_wp]
    real(wp),dimension(4),parameter :: lon_180 = [170.0_wp, -170.0_wp, -170.0_wp, 170.0_wp] !! crosses 180 deg

    real(wp),dimension(8) :: cap_lon, cap_lat !! region around a pole
    real(wp),dimension(4) :: x, y
    real(wp) :: edge_lat, h, d
    integer  :: i, l

    ! simple box, either open or closed, and with different longitude conventions:
    call check_sphere( 0.0_wp,  0.0_wp, lon,lat, 1)
    call check_sphere(19.0_wp, -9.0_wp, lon,lat, 1)
    call check_sphere(21.0_wp,  0.0_wp, lon,lat, -1, -1.0_wp)
    call check_sphere( 0.0_wp, 80.0_wp, lon,lat, -1)
    call check_sphere(180.0_wp, 0.0_wp, lon,lat, -1) ! the opposite point
    call check_sphere( 0.0_wp,  0.0_wp, [lon,lon(1)],[lat,lat(1)], 1)
    call check_sphere( 0.0_wp,  0.0_wp, [lon,lon(1)+360.0_wp],[lat,lat(1)], 1)
    call check_sphere(360.0_wp, 0.0_wp, lon+720.0_wp,lat, 1)

    ! the edges are great circles, not parallels:
    edge_lat = atan(tan(10.0_wp*deg2rad)/cos(20.0_wp*deg2rad))*rad2deg
    call check(edge_lat>10.6_wp,'latitude of the edge')
    call check_sphere(0.0_wp, 10.3_wp, lon,lat, 1, edge_lat-10.3_wp)
    call check_sphere(0.0_wp, 12.0_wp, lon,lat,-1, edge_lat-12.0_wp)

    ! on the path:
    call check_sphere(lon(1),  lat(1), lon,lat, 0, 0.0_wp)   ! vertices
    call check_sphere(lon(3),  lat(3), lon,lat, 0, 0.0_wp)
    call check_sphere(20.0_wp, 5.0_wp, lon,lat, 0, 0.0_wp)   ! edges
    call check_sphere(0.0_wp,edge_lat, lon,lat, 0, 0.0_wp)
    call check_sphere(-20.0_wp,0.0_wp, lon,lat, 0, 0.0_wp)   ! the edge that closes the path

    ! tolerance:
    call locpt_sphere(19.9_wp*deg2rad,0.0_wp,lon*deg2rad,lat*deg2rad,4,l,tol=0.2_wp*deg2rad)
    call check(l==0,'locpt_sphere: inside tolerance')
    call locpt_sphere(20.1_wp*deg2rad,0.0_wp,lon*deg2rad,lat*deg2rad,4,l,tol=0.2_wp*deg2rad)
    call check(l==0,'locpt_sphere: outside tolerance')
    call locpt_sphere(19.9_wp*deg2rad,0.0_wp,lon*deg2rad,lat*deg2rad,4,l,tol=0.05_wp*deg2rad)
    call check(l==1,'locpt_sphere: not within tolerance')

    ! clockwise: the inside is the rest of the sphere
    call check_sphere( 0.0_wp,  0.0_wp, lon(4:1:-1),lat(4:1:-1), -1)
    call check_sphere( 0.0_wp, 80.0_wp, lon(4:1:-1),lat(4:1:-1), 1)
    call check_sphere(180.0_wp, 0.0_wp, lon(4:1:-1),lat(4:1:-1), 1)

    ! crosses the 180 deg meridian:
    call check_sphere( 180.0_wp, 0.0_wp, lon_180,lat, 1, 10.0_wp)
    call check_sphere(-180.0_wp, 0.0_wp, lon_180,lat, 1, 10.0_wp)
    call check_sphere( 175.0_wp, 0.0_wp, lon_180,lat, 1, 5.0_wp)
    call check_sphere(-165.0_wp, 0.0_wp, lon_180,lat, -1, -5.0_wp)
    call check_sphere(   0.0_wp, 0.0_wp, lon_180,lat, -1)

    ! regions that contain a pole:
    cap_lon  = [(45.0_wp*i, i=0,7)]
    cap_lat  = 70.0_wp
    edge_lat = atan(tan(70.0_wp*deg2rad)/cos(22.5_wp*deg2rad))*rad2deg
    call check_sphere(  0.0_wp, 90.0_wp, cap_lon,cap_lat, 1, 90.0_wp-edge_lat)
    call check_sphere( 33.0_wp, 80.0_wp, cap_lon,cap_lat, 1)
    call check_sphere(200.0_wp, 60.0_wp, cap_lon,cap_lat, -1)
    call check_sphere(  0.0_wp,-90.0_wp, cap_lon,cap_lat, -1, -160.0_wp)
    call check_sphere(  0.0_wp,-90.0_wp, cap_lon(8:1:-1),-cap_lat, 1, 90.0_wp-edge_lat)
    call check_sphere(  0.0_wp, 90.0_wp, cap_lon,-cap_lat, 1, 160.0_wp) ! almost all of the sphere
    call check_sphere( 10.0_wp,-85.0_wp, cap_lon,-cap_lat, -1)
    call check_sphere(100.0_wp,  0.0_wp, cap_lon,0.0_wp*cap_lat, 0, 0.0_wp) ! a hemisphere
    call check_sphere(100.0_wp,  1.0_wp, cap_lon,0.0_wp*cap_lat, 1, 1.0_wp)
    call check_sphere(100.0_wp, -1.0_wp, cap_lon,0.0_wp*cap_lat, -1, -1.0_wp)

    ! a 100 m box, for points 1 m from the edge:
    h = 0.05_wp/r ! half width [rad]
    x = 1.0_wp + [-h,h,h,-h]
    y = [-h,-h,h,h]
    d = distance_from_point_to_spherical_path(1.0_wp+h-0.001_wp/r,0.0_wp,x,y,4,r)
    call compare('small box: inside',[d],[0.001_wp],1.0e-11_wp)
    d = distance_from_point_to_spherical_path(1.0_wp+h+0.001_wp/r,0.0_wp,x,y,4,r)
    call compare('small box: outside',[d],[-0.001_wp],1.0e-11_wp)

    ! a 2 cm box:
    h = 1.0e-5_wp/r
    x = 1.0_wp + [-h,h,h,-h]
    y = [-h,-h,h,h]
    call locpt_sphere(1.0_wp,0.0_wp,x,y,4,l)
    call check(l==1,'very small box: inside')
    call locpt_sphere(1.0_wp+2.0_wp*h,0.0_wp,x,y,4,l)
    call check(l==-1,'very small box: outside')

    ! paths that don't have an inside:
    call check_sphere(3.0_wp, 0.0_wp, [0.0_wp],[0.0_wp], -1, -3.0_wp)
    call check_sphere(0.0_wp, 0.0_wp, [0.0_wp],[0.0_wp], 0, 0.0_wp)
    call check_sphere(5.0_wp, 2.0_wp, [0.0_wp,10.0_wp],[0.0_wp,0.0_wp], -1, -2.0_wp)
    call check_sphere(5.0_wp, 0.0_wp, [0.0_wp,10.0_wp],[0.0_wp,0.0_wp], 0, 0.0_wp)
    call locpt_sphere(0.0_wp,0.0_wp,x,y,0,l)
    call check(l==-1,'locpt_sphere: no vertices')

    end subroutine test_geometry_sphere
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check the location of a point relative to a path on a sphere. The angles are in deg.

    subroutine check_sphere(lon0,lat0,lon,lat,l,d)

    real(wp),intent(in) :: lon0,lat0
    real(wp),dimension(:),intent(in) :: lon,lat
    integer,intent(in) :: l            !! expected output from [[locpt_sphere]]
    real(wp),intent(in),optional :: d  !! expected distance (<0 if outside)

    integer  :: l_actual
    real(wp) :: d_actual

    call locpt_sphere(lon0*deg2rad,lat0*deg2rad,lon*deg2rad,lat*deg2rad,size(lon),l_actual)
    d_actual = distance_from_point_to_spherical_path(lon0*deg2rad,lat0*deg2rad,&
                                                     lon*deg2rad,lat*deg2rad,size(lon),rad2deg)
    write(*,'(A,2F8.2,I4,F9.3)') 'spherical path: ', lon0, lat0, l_actual, d_actual
    call check(l_actual==l,'locpt_sphere')
    if (l/=0) call check((d_actual>0.0_wp) .eqv. (l==1),'distance_from_point_to_spherical_path: sign')
    if (present(d)) call compare('distance_from_point_to_spherical_path',[d_actual],[d],1.0e-12_wp)

    end subroutine check_sphere
!*****************************************************************************************

!*****************************************************************************************
!>
!  Test [[locpt_sphere]] and [[distance_from_point_to_spherical_path]] with random regions
!  of all sizes.
!
!  The vertices are at random angular distances from a center, at equally spaced azimuths.
!  An arc from the center to the opposite point crosses the path once, so the correct result
!  is known from the edge at the same azimuth as the point. The distance is compared to the
!  minimum distance to many points on the path.

    subroutine test_geometry_sphere_random()

    integer,parameter :: n = 9           !! number of vertices
    integer,parameter :: n_regions = 300
    integer,parameter :: n_points = 50   !! points for each region
    integer,parameter :: n_edge = 200    !! points on each edge, for the distance

    real(wp),dimension(3,0:n) :: v
    real(wp),dimension(3) :: c,e1,e2,q,p
    real(wp),dimension(n) :: lon,lat
    real(wp),dimension(4) :: u
    real(wp) :: rho,az,d,dmin,r,lon0,lat0,s,step
    integer  :: i,j,k,m,l,n_inside,seed_size
    logical  :: inside

    call random_seed(size=seed_size)
    call random_seed(put=[(12345+i, i=1,seed_size)])

    n_inside = 0
    do i = 1, n_regions

        ! center, and two axes perpendicular to it (e1 x e2 = c):
        call random_number(u)
        c  = spherical_to_cartesian(1.0_wp, twopi*u(1), asin(2.0_wp*u(2)-1.0_wp))
        e1 = unit(cross(c, merge(x_unit,y_unit,abs(c(1))<0.5_wp)))
        e2 = cross(c,e1)

        do j = 0, n-1
            call random_number(rho)
            rho = (5.0_wp + 170.0_wp*rho)*deg2rad
            if (mod(i,3)==1) rho = rho/20.0_wp ! smaller regions
            az  = j*twopi/n
            v(:,j) = cos(rho)*c + sin(rho)*(cos(az)*e1 + sin(az)*e2)
            call cartesian_to_spherical(v(:,j),r,lon(j+1),lat(j+1))
        end do
        v(:,n) = v(:,0)

        do k = 1, n_points

            call random_number(u)
            q = spherical_to_cartesian(1.0_wp, twopi*u(1), asin(2.0_wp*u(2)-1.0_wp))
            if (mod(i,3)==1) q = unit(c + 0.15_wp*(2.0_wp*u(1:3)-1.0_wp))
            call cartesian_to_spherical(q,r,lon0,lat0)

            ! the edge at the azimuth of the point:
            az = modulo(atan2(dot_product(q,e2),dot_product(q,e1)),twopi)
            j  = min(n-1,int(az*n/twopi))
            s  = dot_product(q,cross(v(:,j),v(:,j+1)))
            inside = s > 0.0_wp
            if (inside) n_inside = n_inside + 1

            call locpt_sphere(lon0,lat0,lon,lat,n,l)
            call check(l==merge(1,-1,inside),'locpt_sphere: random region')

            ! distance (the samples are not farther apart than `step`):
            d    = distance_from_point_to_spherical_path(lon0,lat0,lon,lat,n,1.0_wp)
            dmin = huge(1.0_wp)
            step = 0.0_wp
            do j = 0, n-1
                rho  = angle_between_vectors(v(:,j),v(:,j+1))
                step = max(step,rho/n_edge)
                do m = 0, n_edge
                    p = (sin((1.0_wp-real(m,wp)/n_edge)*rho)*v(:,j) + &
                         sin(real(m,wp)/n_edge*rho)*v(:,j+1))/sin(rho)
                    dmin = min(dmin,2.0_wp*asin(min(1.0_wp,0.5_wp*norm2(p-q))))
                end do
            end do
            call check((d>0.0_wp) .eqv. inside,'spherical distance: random region: sign')
            call check(abs(d)<=dmin+1.0e-12_wp .and. abs(d)>=dmin-0.5_wp*step-1.0e-12_wp, &
                       'spherical distance: random region')

        end do
    end do
    write(*,'(A,I6,A,I6,A)') 'random spherical regions: ', n_regions*n_points, &
                             ' points, ', n_inside, ' inside'

    end subroutine test_geometry_sphere_random
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[newton_module]].

    subroutine test_newton()

    real(wp),parameter :: tol = 1.0e-14_wp
    real(wp) :: xs,fx
    integer :: iflag

    ! x**2 - 2 = 0
    call newton(1.0_wp,f,dfdx,tol,0.0_wp,20,xs,fx,iflag)
    call check(iflag==0,'newton: f tolerance')
    call compare('newton',[xs,fx],[sqrt(2.0_wp),0.0_wp],tol)

    call newton(-1.0_wp,f,dfdx,0.0_wp,1.0e-10_wp,20,xs,fx,iflag)
    call check(iflag==1,'newton: x tolerance')
    call compare('newton: other root',[xs],[-sqrt(2.0_wp)],tol)

    call newton(0.0_wp,f,dfdx,tol,tol,20,xs,fx,iflag)
    call check(iflag==-1,'newton: zero derivative')

    call newton(1.0_wp,f,dfdx,tol,tol,2,xs,fx,iflag)
    call check(iflag==-2,'newton: max iterations')

    ! these start where the newton step is outside of the bounds:
    call newton_bounded(1.0e-3_wp,f,dfdx,0.0_wp,10.0_wp,tol,0.0_wp,100,xs,fx,iflag)
    call check(iflag==0,'newton_bounded: f tolerance')
    call compare('newton_bounded',[xs],[sqrt(2.0_wp)],tol)
    call newton_bounded(0.0_wp,f,dfdx,-10.0_wp,0.0_wp,0.0_wp,1.0e-10_wp,100,xs,fx,iflag)
    call check(iflag==1,'newton_bounded: x tolerance')
    call compare('newton_bounded: other root',[xs],[-sqrt(2.0_wp)],tol)
    call newton_bounded(1.0e-3_wp,f,dfdx,0.0_wp,10.0_wp,tol,tol,2,xs,fx,iflag)
    call check(iflag==-2,'newton_bounded: max iterations')
    ! if the step is zero then it has converged (it must not go back to bisection):
    call newton_bounded(1.0_wp,f_roundoff,dfdx_roundoff,0.0_wp,3.0_wp,0.0_wp,1.0e-10_wp,5,xs,fx,iflag)
    call check(iflag==1,'newton_bounded: zero step')
    call compare('newton_bounded: zero step',[xs],[2.0_wp],0.0_wp)

    end subroutine test_newton

    subroutine f(x,fx) !! function for [[test_newton]]
    real(wp),intent(in)  :: x
    real(wp),intent(out) :: fx
    fx = x**2 - 2.0_wp
    end subroutine f

    subroutine dfdx(x,dfx) !! derivative of `f`
    real(wp),intent(in)  :: x
    real(wp),intent(out) :: dfx
    dfx = 2.0_wp*x
    end subroutine dfdx

    subroutine f_roundoff(x,fx) !! a function that is not exactly zero at the root
    real(wp),intent(in)  :: x
    real(wp),intent(out) :: fx
    fx = (x - 2.0_wp) + 1.0e-30_wp
    end subroutine f_roundoff

    subroutine dfdx_roundoff(x,dfx) !! derivative of `f_roundoff`
    real(wp),intent(in)  :: x
    real(wp),intent(out) :: dfx
    dfx = 1.0_wp
    end subroutine dfdx_roundoff
!*****************************************************************************************

!*****************************************************************************************
!>
!  More tests for [[string_module]] (see also `string_test.f90`).

    subroutine test_string()

    call check_string('lchop: chars are too long', lchop('ab','abc'),        'ab')
    call check_string('lchop: everything',         lchop('abc','abc'),       '')
    call check_string('lchop: keep the spaces',    lchop('abc  ','abc'),     '  ')
    call check_string('lchop: nothing to chop',    lchop('abc','bc'),        'abc')
    call check_string('rchop: nothing to chop',    rchop('abc','ab'),        'abc')
    call check_string('reverse: empty',            reverse(''),              '')
    call check_string('strip: spaces',             strip('  a b '),          'a b')
    call check_string('strip: blank chars',        strip('  a b ',' '),      'a b')
    call check_string('strip: one char left',      strip('xxaxx','x'),       'a')
    call check_string('strip: one char',           strip('a','x'),           'a')
    call check_string('strip: two chars left',     strip('xabx','x'),        'ab')
    call check_string('strip: everything',         strip('xxx','x'),         '')
    call check_string('strip: empty',              strip('','x'),            '')

    end subroutine test_string

    subroutine check_string(name,actual,expected)
    !! the length is also checked, since trailing spaces are ignored by `==`
    character(len=*),intent(in) :: name,actual,expected
    call check(len(actual)==len(expected) .and. actual==expected, name//': ['//actual//']')
    end subroutine check_string
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[eispack_module]]. All of the eigenvalues and eigenvectors are
!  checked using the definition \( \mathbf{A} \mathbf{v} = \lambda \mathbf{v} \).

    subroutine test_eispack()

    real(wp),dimension(6,6) :: a
    real(wp),dimension(2,2) :: j
    real(wp),dimension(:),allocatable :: e
    real(wp),dimension(:,:),allocatable :: v
    real(wp),dimension(20,20) :: r20
    integer :: n_results,ierr,i,k,icase,iseed(100)

    ! general matrices (including sizes where there are both real and complex eigenvalues):
    call random_seed(size=k)
    iseed = [(37*i,i=1,100)]
    call random_seed(put=iseed(1:k))
    do icase = 1, 50
        k = 1 + mod(icase,20)
        call random_number(r20)
        call check_eigen('random matrix',k,r20(1:k,1:k)-0.5_wp,1.0e-12_wp)
    end do

    ! badly scaled, so that it has to be balanced:
    call random_number(r20)
    do i = 1, 6
        a(i,:) = r20(i,1:6)*10.0_wp**(2*i)
    end do
    do i = 1, 6
        a(:,i) = a(:,i)*10.0_wp**(-2*i)
    end do
    call check_eigen('badly scaled matrix',6,a,1.0e-6_wp)

    ! the first and last rows isolate an eigenvalue (the matrix is permuted):
    a = r20(1:6,1:6)
    a(2,:) = 0.0_wp; a(2,2) = 3.0_wp
    a(:,5) = 0.0_wp; a(5,5) = -4.0_wp
    call check_eigen('reducible matrix',6,a,1.0e-12_wp)

    ! triangular and permuted triangular matrices:
    a = 0.0_wp
    do i = 1, 6
        a(i,i:) = r20(i,i:6)
        a(i,i) = 1.0_wp*i
    end do
    call check_eigen('upper triangular',6,a,1.0e-11_wp)
    call check_eigen('lower triangular',6,transpose(a),1.0e-11_wp)
    call check_eigen('permuted triangular',6,a([3,1,6,2,5,4],[3,1,6,2,5,4]),1.0e-11_wp)

    call check_eigen('diagonal',4,2.0_wp*identity(4),0.0_wp)
    call check_eigen('zero',3,0.0_wp*identity(3),0.0_wp)

    ! defective matrices (repeated eigenvalues with only one eigenvector):
    call check_eigen('jordan block',2,reshape([2.0_wp,0.0_wp,1.0_wp,2.0_wp],[2,2]),1.0e-12_wp)

    ! this one needs the exceptional shifts (the cube roots of 1 are the eigenvalues):
    call check_eigen('cyclic permutation',3,reshape([0.0_wp,1.0_wp,0.0_wp,&
                                                     0.0_wp,0.0_wp,1.0_wp,&
                                                     1.0_wp,0.0_wp,0.0_wp],[3,3]),1.0e-12_wp)
    a = 0.0_wp
    do i = 1, 6
        a(1+mod(i,6),i) = 1.0_wp
    end do
    call check_eigen('cyclic permutation',6,a,1.0e-12_wp)

    ! real eigenvalues only:
    call compute_real_eigenvalues_and_normalized_eigenvectors(3,&
                        reshape([1.0_wp,2.0_wp,0.0_wp,-2.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,7.0_wp],[3,3]),&
                        e,v,n_results,ierr)
    call check(ierr==0 .and. n_results==1,'real eigenvalues: number of results')
    call compare('real eigenvalues',e,[7.0_wp],1.0e-14_wp)
    call compare('real eigenvalues: vector',abs(v(:,1)),[0.0_wp,0.0_wp,1.0_wp],1.0e-14_wp)

    ! no real eigenvalues:
    j = reshape([0.0_wp,-1.0_wp,1.0_wp,0.0_wp],[2,2])
    call compute_real_eigenvalues_and_normalized_eigenvectors(2,j,e,v,n_results,ierr)
    call check(ierr==0 .and. n_results==0,'no real eigenvalues')

    end subroutine test_eispack
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute all the eigenvalues and eigenvectors of a matrix, and check them.

    subroutine check_eigen(name,n,a,tol)

    character(len=*),intent(in) :: name
    integer,intent(in) :: n
    real(wp),dimension(n,n),intent(in) :: a
    real(wp),intent(in) :: tol

    real(wp),dimension(n,2) :: w
    real(wp),dimension(n,n) :: z
    complex(wp),dimension(n) :: v
    complex(wp) :: lambda
    integer :: i,ierr
    real(wp) :: anorm

    call compute_eigenvalues_and_eigenvectors(n,a,w,z,ierr)
    call check(ierr==0,'eispack: '//name//': ierr')

    anorm = maxval(abs(a))
    i = 0
    do
        i = i + 1
        if (i>n) exit
        lambda = cmplx(w(i,1),w(i,2),wp)
        if (w(i,2)==0.0_wp) then
            v = cmplx(z(:,i),0.0_wp,wp)
        else
            ! complex pair. the one with the positive imaginary part is first
            call check(i<n,'eispack: '//name//': complex pair')
            call check(w(i,2)>0.0_wp,'eispack: '//name//': order of complex pair')
            call compare('eispack: '//name//': complex pair',w(i+1,:),[w(i,1),-w(i,2)],0.0_wp)
            v = cmplx(z(:,i),z(:,i+1),wp)
            i = i + 1
        end if
        call check(maxval(abs(v))>0.0_wp,'eispack: '//name//': zero vector')
        call compare('eispack: '//name,abs(matmul(a,v)-lambda*v)/(maxval(abs(v))*max(anorm,tiny(1.0_wp))),&
                     spread(0.0_wp,1,n),tol)
    end do

    ! the sum of the eigenvalues is the trace:
    call compare('eispack: '//name//': trace',[sum(w(:,1))],[matrix_trace(n,a)],n*anorm*max(tol,epsilon(1.0_wp)))

    end subroutine check_eigen
!*****************************************************************************************

!*****************************************************************************************
!>
!  Function for [[hybrd]]: The Broyden tridiagonal function.

    subroutine broyden(n,x,fvec,iflag)

    integer,intent(in)                :: n
    real(wp),dimension(n),intent(in)  :: x
    real(wp),dimension(n),intent(out) :: fvec
    integer,intent(inout)             :: iflag

    real(wp),dimension(0:n+1) :: xx

    if (iflag==0) then
        ! just printing. `fvec` must not be changed
        n_print = n_print + 1
        call keep(fvec)
        return
    end if

    n_calls = n_calls + 1
    if (max_calls>0 .and. n_calls>max_calls) iflag = -7

    xx = 0.0_wp
    xx(1:n) = x
    fvec = (3.0_wp-2.0_wp*xx(1:n))*xx(1:n) - xx(0:n-1) - 2.0_wp*xx(2:n+1) + 1.0_wp

    end subroutine broyden

    subroutine keep(x) !! does nothing (avoids a warning that the array isn't set)
    real(wp),dimension(:),intent(inout) :: x
    if (size(x)<0) x = 0.0_wp
    end subroutine keep
!*****************************************************************************************

!*****************************************************************************************
!>
!  Function and jacobian for [[hybrj]]: The Broyden tridiagonal function.

    subroutine broyden_jac(n,x,fvec,fjac,ldfjac,iflag)

    integer,intent(in)                       :: n
    real(wp),dimension(n),intent(in)         :: x
    integer,intent(in)                       :: ldfjac
    real(wp),dimension(n),intent(out)        :: fvec
    real(wp),dimension(ldfjac,n),intent(out) :: fjac
    integer,intent(inout)                    :: iflag

    integer :: i

    select case (iflag)
    case(2)
        call keep(fvec)
        fjac = 0.0_wp
        do i = 1, n
            fjac(i,i) = 3.0_wp - 4.0_wp*x(i)
            if (i>1) fjac(i,i-1) = -1.0_wp
            if (i<n) fjac(i,i+1) = -2.0_wp
        end do
    case default
        call broyden(n,x,fvec,iflag)
    end select

    end subroutine broyden_jac
!*****************************************************************************************

!*****************************************************************************************
!>
!  Function and jacobian for [[hybrj]]: Powell's badly scaled function.
!  The solution is (1.098e-5, 9.106).

    subroutine powell_jac(n,x,fvec,fjac,ldfjac,iflag)

    integer,intent(in)                       :: n
    real(wp),dimension(n),intent(in)         :: x
    integer,intent(in)                       :: ldfjac
    real(wp),dimension(n),intent(out)        :: fvec
    real(wp),dimension(ldfjac,n),intent(out) :: fjac
    integer,intent(inout)                    :: iflag

    select case (iflag)
    case(1)
        fvec = [1.0e4_wp*x(1)*x(2) - 1.0_wp, exp(-x(1)) + exp(-x(2)) - 1.0001_wp]
    case(2)
        fjac(1,:) = [1.0e4_wp*x(2), 1.0e4_wp*x(1)]
        fjac(2,:) = [-exp(-x(1)), -exp(-x(2))]
    end select

    end subroutine powell_jac
!*****************************************************************************************

!*****************************************************************************************
!>
!  Function with no root. Used to check the `info` outputs.

    subroutine no_root(n,x,fvec,iflag)

    integer,intent(in)                :: n
    real(wp),dimension(n),intent(in)  :: x
    real(wp),dimension(n),intent(out) :: fvec
    integer,intent(inout)             :: iflag

    fvec = x**2 + 1.0_wp

    end subroutine no_root

    subroutine no_root_jac(n,x,fvec,fjac,ldfjac,iflag) !! function and jacobian

    integer,intent(in)                       :: n
    real(wp),dimension(n),intent(in)         :: x
    integer,intent(in)                       :: ldfjac
    real(wp),dimension(n),intent(out)        :: fvec
    real(wp),dimension(ldfjac,n),intent(out) :: fjac
    integer,intent(inout)                    :: iflag

    integer :: i

    if (iflag==1) then
        call no_root(n,x,fvec,iflag)
    else
        fjac = 0.0_wp
        do i = 1, n
            fjac(i,i) = 2.0_wp*x(i)
        end do
    end if

    end subroutine no_root_jac
!*****************************************************************************************

!*****************************************************************************************
!>
!  Wrapper for [[hybrd]].

    subroutine call_hybrd(fcn,n,x,fvec,xtol,maxfev,ml,mu,diag,mode,nprint,info,nfev)

    interface
        subroutine fcn(n,x,fvec,iflag)
        import :: wp
        integer,intent(in)                :: n
        real(wp),dimension(n),intent(in)  :: x
        real(wp),dimension(n),intent(out) :: fvec
        integer,intent(inout)             :: iflag
        end subroutine fcn
    end interface
    integer,intent(in) :: n,maxfev,ml,mu,mode,nprint
    real(wp),dimension(n),intent(inout) :: x,diag
    real(wp),dimension(n),intent(out) :: fvec
    real(wp),intent(in) :: xtol
    integer,intent(out) :: info,nfev

    real(wp),dimension(n,n) :: fjac
    real(wp),dimension((n*(n+1))/2) :: r
    real(wp),dimension(n) :: qtf,wa1,wa2,wa3,wa4

    call hybrd(fcn,n,x,fvec,xtol,maxfev,ml,mu,0.0_wp,diag,mode,100.0_wp,nprint,info,nfev,&
               fjac,n,r,size(r),qtf,wa1,wa2,wa3,wa4)

    end subroutine call_hybrd
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[hybrd]] and [[hybrd1]].

    subroutine test_hybrd()

    integer,parameter :: n = 9
    real(wp),dimension(n) :: x1,x2,x3,fvec,diag
    integer :: info,nfev_full,nfev_band,nfev

    ! dense jacobian:
    x1 = -1.0_wp
    call call_hybrd(broyden,n,x1,fvec,1.0e-10_wp,2000,n-1,n-1,diag,1,0,info,nfev_full)
    call check(info==1,'hybrd: info')
    call compare('hybrd',fvec,spread(0.0_wp,1,n),1.0e-9_wp)

    ! banded jacobian. The root must be the same, with less function evaluations:
    x2 = -1.0_wp
    call call_hybrd(broyden,n,x2,fvec,1.0e-10_wp,2000,1,1,diag,1,0,info,nfev_band)
    call check(info==1,'hybrd: banded: info')
    call compare('hybrd: banded',fvec,spread(0.0_wp,1,n),1.0e-9_wp)
    call compare('hybrd: banded: x',x2,x1,1.0e-9_wp)
    call check(nfev_band<nfev_full,'hybrd: banded: number of function evaluations')

    ! user-specified scaling, and printing:
    x3 = -1.0_wp
    diag = 2.0_wp
    n_print = 0
    call call_hybrd(broyden,n,x3,fvec,1.0e-10_wp,2000,1,1,diag,2,1,info,nfev)
    call check(info==1,'hybrd: scaled: info')
    call compare('hybrd: scaled: x',x3,x1,1.0e-9_wp)
    call compare('hybrd: scaled: diag',diag,spread(2.0_wp,1,n),0.0_wp)
    call check(n_print>2,'hybrd: printing')

    ! simple version:
    x3 = -1.0_wp
    call hybrd1(broyden,n,x3,fvec,1.0e-10_wp,info)
    call check(info==1,'hybrd1: info')
    call compare('hybrd1: x',x3,x1,1.0e-9_wp)

    end subroutine test_hybrd
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[hybrj]] and [[hybrj1]].

    subroutine test_hybrj()

    integer,parameter :: n = 9
    integer,parameter :: lwa = (n*(n+13))/2
    real(wp),dimension(n) :: x1,x2,fvec,diag,qtf,wa1,wa2,wa3,wa4
    real(wp),dimension(n,n) :: fjac
    real(wp),dimension((n*(n+1))/2) :: r
    real(wp),dimension(lwa) :: wa
    real(wp),dimension(2) :: x,f2
    real(wp),dimension(2,2) :: fjac2
    integer :: info,nfev,njev

    x1 = -1.0_wp
    call hybrd1(broyden,n,x1,fvec,1.0e-12_wp,info)
    call check(info==1,'hybrj: reference solution')

    x2 = -1.0_wp
    call hybrj1(broyden_jac,n,x2,fvec,fjac,n,1.0e-12_wp,info,wa,lwa)
    call check(info==1,'hybrj1: info')
    call compare('hybrj1',fvec,spread(0.0_wp,1,n),1.0e-11_wp)
    call compare('hybrj1: x',x2,x1,1.0e-11_wp)
    ! the output is the orthogonal matrix from the QR factorization:
    call compare_matrix('hybrj1: fjac',matmul(transpose(fjac),fjac),identity(n),1.0e-13_wp)

    ! user-specified scaling, and printing:
    x2 = -1.0_wp
    diag = 2.0_wp
    n_print = 0
    call hybrj(broyden_jac,n,x2,fvec,fjac,n,1.0e-12_wp,200,diag,2,100.0_wp,1,info,nfev,njev,&
               r,size(r),qtf,wa1,wa2,wa3,wa4)
    call check(info==1,'hybrj: info')
    call compare('hybrj: x',x2,x1,1.0e-11_wp)
    call check(njev>=1 .and. njev<nfev,'hybrj: number of jacobian evaluations')
    call check(n_print>2,'hybrj: printing')

    ! badly scaled problem:
    x = [0.0_wp,1.0_wp]
    call hybrj1(powell_jac,2,x,f2,fjac2,2,1.0e-12_wp,info,wa,15)
    call check(info==1,'hybrj1: powell: info')
    call compare('hybrj1: powell',f2,[0.0_wp,0.0_wp],1.0e-9_wp)
    call compare('hybrj1: powell: x',x,[1.098159e-5_wp,9.106146_wp],1.0e-5_wp)

    end subroutine test_hybrj
!*****************************************************************************************

!*****************************************************************************************
!>
!  Error cases for [[minpack_module]].

    subroutine test_minpack_errors()

    integer,parameter :: n = 5
    integer,parameter :: lwa = (n*(n+13))/2
    real(wp),dimension(n) :: x,fvec,diag
    real(wp),dimension(n,n) :: fjac
    real(wp),dimension(lwa) :: wa
    integer :: info,nfev

    diag = 1.0_wp

    ! improper inputs:
    x = -1.0_wp
    call hybrd1(broyden,n,x,fvec,-1.0_wp,info)
    call check(info==0,'hybrd1: invalid tolerance')
    call hybrj1(broyden_jac,n,x,fvec,fjac,n,-1.0_wp,info,wa,lwa)
    call check(info==0,'hybrj1: invalid tolerance')
    call hybrj1(broyden_jac,n,x,fvec,fjac,n,1.0_wp,info,wa,lwa-1)
    call check(info==0,'hybrj1: invalid lwa')
    call call_hybrd(broyden,n,x,fvec,1.0e-10_wp,0,1,1,diag,1,0,info,nfev)
    call check(info==0,'hybrd: invalid maxfev')
    diag(2) = -1.0_wp
    call call_hybrd(broyden,n,x,fvec,1.0e-10_wp,100,1,1,diag,2,0,info,nfev)
    call check(info==0,'hybrd: invalid diag')

    ! too many function evaluations:
    x = -1.0_wp
    call call_hybrd(broyden,n,x,fvec,1.0e-10_wp,7,n,n,diag,1,0,info,nfev)
    call check(info==2,'hybrd: maxfev')

    ! stopped by the user:
    x = -1.0_wp
    n_calls = 0
    max_calls = 3
    call hybrd1(broyden,n,x,fvec,1.0e-10_wp,info)
    call check(info==-7,'hybrd1: stopped by user')
    x = -1.0_wp
    n_calls = 0
    call hybrj1(broyden_jac,n,x,fvec,fjac,n,1.0e-10_wp,info,wa,lwa)
    call check(info==-7,'hybrj1: stopped by user')
    max_calls = 0

    ! there is no solution:
    x = 3.0_wp
    call hybrd1(no_root,n,x,fvec,1.0e-10_wp,info)
    call check(info==4,'hybrd1: no progress')
    x = 3.0_wp
    call hybrj1(no_root_jac,n,x,fvec,fjac,n,1.0e-10_wp,info,wa,lwa)
    call check(info==4,'hybrj1: no progress')

    end subroutine test_minpack_errors
!*****************************************************************************************

!*****************************************************************************************
end program math_tests
!*****************************************************************************************
