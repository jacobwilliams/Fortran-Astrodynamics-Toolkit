!*****************************************************************************************
!> author: Jacob Williams
!  date: 2012
!
!  Geometry routines.

    module geometry_module

    use kind_module,      only: wp
    use numbers_module,   only: zero, one
    use vector_module,    only: cross, spherical_to_cartesian

    implicit none

    private

    !public routines:
    public :: locpt
    public :: distance_from_point_to_line
    public :: distance_from_point_to_line_segment
    public :: distance_from_point_to_path
    public :: locpt_sphere
    public :: distance_from_point_to_spherical_path

    !unit test routine:
    public :: geometry_unit_test

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  given a polygonal line connecting the vertices (x(i),y(i))
!  (i = 1,...,n) taken in this order. it is assumed that the
!  polygonal path is a loop, where (x(n),y(n)) = (x(1),y(1))
!  or there is an arc from (x(n),y(n)) to (x(1),y(1)).
!
!  (x0,y0) is an arbitrary point and l and m are variables.
!  l and m are assigned the following values:
!
!     l = -1   if (x0,y0) is outside the polygonal path
!     l =  0   if (x0,y0) lies on the polygonal path
!     l =  1   if (x0,y0) is inside the polygonal path
!
!  m = 0 if (x0,y0) is on or outside the path. if (x0,y0)
!  is inside the path then m is the winding number of the
!  path around the point (x0,y0).
!
!# History
!  * Original version from the NSWC Library
!  * Modified by J. Williams : 08/04/2012 : refactored to modern Fortran

    pure subroutine locpt (x0, y0, x, y, n, l, m)

    implicit none

    !arguments:
    integer,intent(in)               :: n
    real(wp),intent(in)              :: x0
    real(wp),intent(in)              :: y0
    real(wp),dimension(n),intent(in) :: x
    real(wp),dimension(n),intent(in) :: y
    integer,intent(out)              :: l
    integer,intent(out)              :: m

    !constants:
    real(wp),parameter :: eps = epsilon(1.0_wp)
    real(wp),parameter :: pi  = atan2(0.0_wp, -1.0_wp)
    real(wp),parameter :: pi2 = 2.0_wp*pi
    real(wp),parameter :: tol = 4.0_wp*eps*pi

    !local variables:
    integer  :: i,n0
    real(wp) :: u,v,theta1,sum,theta,angle,thetai

    n0 = n
    if (x(1) == x(n) .and. y(1) == y(n)) n0 = n - 1
    l = -1
    m = 0
    u = x(1) - x0
    v = y(1) - y0

    if (u == 0.0_wp .and. v == 0.0_wp) then

        l = 0  !(x0, y0) is on the boundary of the path

    else

        if (n0 >= 2) then

            theta1 = atan2(v, u)
            sum = 0.0_wp
            theta = theta1

            do i = 2,n0

                u = x(i) - x0
                v = y(i) - y0

                if (u == 0.0_wp .and. v == 0.0_wp) then
                    l = 0  !(x0, y0) is on the boundary of the path
                    exit
                end if

                thetai = atan2(v, u)
                angle = abs(thetai - theta)
                if (abs(angle - pi) < tol) then
                    l = 0  !(x0, y0) is on the boundary of the path
                    exit
                end if

                if (angle > pi) angle = angle - pi2
                if (theta > thetai) angle = -angle
                sum = sum + angle
                theta = thetai

            end do

            if (l/=0) then

                angle = abs(theta1 - theta)
                if (abs(angle - pi) < tol) then

                    l = 0  !(x0, y0) is on the boundary of the path

                else

                    if (angle > pi) angle = angle - pi2
                    if (theta > theta1) angle = -angle
                    sum = sum + angle    !sum = 2*pi*m where m is the winding number
                    m = abs(sum)/pi2 + 0.2_wp
                    if (m /= 0) then
                        l = 1
                        if (sum < 0.0_wp) m = -m
                    end if

                end if

            end if

        end if

    end if

    end subroutine locpt
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date:8/2012
!
!  Compute the distance between the point X and the line defined
!  by the two points X1 and X2.
!
!# References
!  1. http://mathworld.wolfram.com/Point-LineDistance2-Dimensional.html

    pure function distance_from_point_to_line (x1, x2, x) result(d)

    implicit none

    real(wp),dimension(3),intent(in) :: x1
    real(wp),dimension(3),intent(in) :: x2
    real(wp),dimension(3),intent(in) :: x
    real(wp)                         :: d

    real(wp),dimension(3) :: x21
    real(wp) :: x21_mag

    x21 = x2 - x1
    x21_mag = norm2(x21)

    if (x21_mag/=0.0_wp) then

        d = norm2( cross( x21, x1 - x ) ) / x21_mag

    else

        d = norm2(x1 - x)

    end if

    end function distance_from_point_to_line
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date:8/2012
!
!  Compute the distance between a line segment and a point.
!
!# References
!  1. http://forums.codeguru.com/showthread.php?194400-Distance-between-point-and-line-segment
!
!@note x,x1,x2 should all be the same length

    pure function distance_from_point_to_line_segment(x1, x2, x) result(d)

    implicit none

    real(wp),dimension(:),intent(in) :: x1
    real(wp),dimension(:),intent(in) :: x2
    real(wp),dimension(:),intent(in) :: x
    real(wp)                         :: d

    real(wp),dimension(size(x1)) :: x12
    real(wp) :: s
    real(wp) :: x12_mag

    x12 = x1 - x2
    x12_mag = norm2(x12)

    if (x12_mag==0.0_wp) then

        d = norm2(x1 - x)

    else

        s = dot_product( x1-x, x12 ) / dot_product( x12, x12 )

        !if the projection is not on the segment,
        ! then use the closest end point:
        if (s<0.0_wp) then
            s = 0.0_wp
        else if (s>1.0_wp) then
            s = 1.0_wp
        end if

        d = norm2( x - x1 + s*x12 )

    end if

    end function distance_from_point_to_line_segment
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date:8/2012
!
!  Compute the distance between a point and a polygonal path.
!  Given a point (x0,y0), and a path (x(n),y(n)), the distance
!  to the path is the distance to the closest line segment (x(i),y(i)).

    function distance_from_point_to_path(x0, y0, x, y, n) result(d)

    implicit none

    !arguments:
    integer,intent(in)                  :: n
    real(wp),intent(in)                 :: x0
    real(wp),intent(in)                 :: y0
    real(wp),dimension(n),intent(in)    :: x
    real(wp),dimension(n),intent(in)    :: y
    real(wp)                            :: d

    integer  :: l,m,i
    real(wp) :: dmin

    !is the point inside, outside, or on the path:
    call locpt (x0, y0, x, y, n, l, m)

    select case(l)

    case(1,-1)    !point is not on the path

        if (n==1) then

            !only one point in the path:
            dmin = norm2([x0-x(1), y0-y(1)])

        else

            dmin = huge(1.0_wp)

            do i=1,n    !loop through all line segments in the path
                        !the distance to the path is the distance from the closest line segment

                if (i<n) then
                    d = distance_from_point_to_line_segment( &
                            [x(i),y(i)], [x(i+1),y(i+1)], [x0,y0])
                else
                    !note: if 1st /= nth point, then have to check that line segment also.
                    if (x(1) /= x(n) .or. y(1) /= y(n)) then
                        d = distance_from_point_to_line_segment( &
                            [x(n),y(n)], [x(1),y(1)], [x0,y0])
                    end if
                end if

                !get lowest value:
                if (d<dmin) dmin = d

            end do

        end if

        !set sign of d:
        d = dmin * l   ! <0 if outside the path
                       ! >0 if inside the path

    case default    !point is on the path

        d = 0.0_wp

    end select

    end function distance_from_point_to_path
!*****************************************************************************************

!*****************************************************************************************
!>
!  Determine if a point on a sphere is inside a region bounded by a polygonal
!  path. This is the spherical version of [[locpt]].
!
!  The path connects the vertices `(lon(i),lat(i))`, `i = 1,...,n`, in this order.
!  The last vertex is connected to the first one (the first vertex may also be
!  repeated at the end). The edges are arcs of great circles, and each must be
!  shorter than 180 deg. The path must not cross itself.
!
!  A closed path divides a sphere into two regions. The *inside* is the one on the
!  left when moving along the path, so the vertices are **counterclockwise** when
!  seen from above the surface. If they are clockwise, the inside is the rest of
!  the sphere. (Note that for [[locpt]], the direction doesn't matter.)
!
!  The region can be of any size, and can contain a pole or cross any meridian.
!  The longitudes do not have to be in a specific range.
!
!  `l` is assigned the following values:
!
!   * `l = -1` if the point is outside the path
!   * `l =  0` if the point is on the path (to within `tol`)
!   * `l =  1` if the point is inside the path
!
!### Method
!  If \( \mathbf{q} \) is the point, and \( \mathbf{d}_i = \mathbf{v}_i - \mathbf{q} \),
!  where \( \mathbf{v}_i \) are the vertices (all unit vectors), then:
!  $$ \sum_i \mathrm{atan2} \left( \mathbf{q} \cdot (\mathbf{d}_i \times \mathbf{d}_{i+1}),
!     \mathbf{d}_i \cdot \mathbf{d}_{i+1} \right) = 2 \pi w - A/2 $$
!  where \( w \) is 1 if the point is inside and 0 if it is outside, and \( A \) is the
!  solid angle of the region \( (0 < A < 4 \pi) \). So, the sum is positive only if the
!  point is inside. Each term is half of the signed solid angle of the spherical
!  triangle formed by the edge and the point opposite \( \mathbf{q} \), with the sign changed.
!  For a small region, this is the sum of the angles used in [[locpt]].
!
!### Notes
!  * For a region on an ellipsoid, geodetic latitudes can be used if they are used for
!    both the point and the vertices. In that case, the edges are only approximately
!    the geodesics of the ellipsoid.
!  * An edge between two vertices at the same latitude does not follow the
!    parallel. To approximate a parallel, add more vertices.
!  * If the solid angle outside the region is not larger than the round-off error, the
!    path is assumed to have no inside. This includes a path that encloses no area. In double
!    precision, it also includes a clockwise path around an area smaller than about
!    1 m^2 on the Earth. There is no such limit for a counterclockwise path.

    pure subroutine locpt_sphere(lon0, lat0, lon, lat, n, l, tol)

    implicit none

    integer,intent(in)               :: n     !! number of vertices
    real(wp),intent(in)              :: lon0  !! longitude of the point [rad]
    real(wp),intent(in)              :: lat0  !! latitude of the point [rad]
    real(wp),dimension(n),intent(in) :: lon   !! longitudes of the vertices [rad]
    real(wp),dimension(n),intent(in) :: lat   !! latitudes of the vertices [rad]
    integer,intent(out)              :: l     !! location of the point (-1, 0, or 1)
    real(wp),intent(in),optional     :: tol   !! the point is on the path if the central angle
                                              !! between them is not greater than this [rad].
                                              !! (default is `100*epsilon`)

    logical  :: inside
    real(wp) :: angle, angle_tol

    angle_tol = 100.0_wp * epsilon(one)
    if (present(tol)) angle_tol = tol

    call locate_on_sphere(lon0, lat0, lon, lat, n, inside, angle)

    if (angle <= angle_tol) then
        l = 0
    else if (inside) then
        l = 1
    else
        l = -1
    end if

    end subroutine locpt_sphere
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute the great-circle distance between a point on a sphere and a polygonal path.
!  This is the spherical version of [[distance_from_point_to_path]]. The distance is
!  positive if the point is inside the path, and negative if it is outside.
!
!  See [[locpt_sphere]] for the definition of the path and the inside.
!  Note that the vertices must be **counterclockwise**.

    pure function distance_from_point_to_spherical_path(lon0, lat0, lon, lat, n, r) result(d)

    implicit none

    integer,intent(in)               :: n     !! number of vertices (at least 1)
    real(wp),intent(in)              :: lon0  !! longitude of the point [rad]
    real(wp),intent(in)              :: lat0  !! latitude of the point [rad]
    real(wp),dimension(n),intent(in) :: lon   !! longitudes of the vertices [rad]
    real(wp),dimension(n),intent(in) :: lat   !! latitudes of the vertices [rad]
    real(wp),intent(in)              :: r     !! radius of the sphere
    real(wp)                         :: d     !! distance (same units as `r`): `>0` if
                                              !! inside, `<0` if outside

    logical  :: inside
    real(wp) :: angle

    call locate_on_sphere(lon0, lat0, lon, lat, n, inside, angle)

    d = r * angle
    if (.not. inside) d = -d

    end function distance_from_point_to_spherical_path
!*****************************************************************************************

!*****************************************************************************************
!>
!  The calculations for [[locpt_sphere]] and [[distance_from_point_to_spherical_path]].

    pure subroutine locate_on_sphere(lon0, lat0, lon, lat, n, inside, angle)

    implicit none

    integer,intent(in)               :: n      !! number of vertices
    real(wp),intent(in)              :: lon0   !! longitude of the point [rad]
    real(wp),intent(in)              :: lat0   !! latitude of the point [rad]
    real(wp),dimension(n),intent(in) :: lon    !! longitudes of the vertices [rad]
    real(wp),dimension(n),intent(in) :: lat    !! latitudes of the vertices [rad]
    logical,intent(out)              :: inside !! if the point is inside the path. (this has
                                               !! no meaning if the point is on the path)
    real(wp),intent(out)             :: angle  !! central angle from the point to the closest
                                               !! point on the path [rad]

    integer :: i
    real(wp),dimension(3) :: q       !! the point
    real(wp),dimension(3) :: v1,v2   !! the ends of an edge
    real(wp),dimension(3) :: d1,d2   !! vectors from the point to `v1` and `v2`
    real(wp),dimension(3) :: normal  !! normal to the plane of the edge
    real(wp) :: s, c, total

    q     = spherical_to_cartesian(one, lon0, lat0)
    total = zero
    angle = huge(one)

    if (n>=1) then

        v2 = spherical_to_cartesian(one, lon(n), lat(n))
        d2 = v2 - q

        do i = 1, n  ! edge from the previous vertex to vertex i

            v1 = v2
            d1 = d2
            v2 = spherical_to_cartesian(one, lon(i), lat(i))
            d2 = v2 - q

            ! in terms of d1 and d2, these are accurate when the point is close to the edge:
            s = dot_product(q, cross(d1,d2))  ! = q . (v1 x v2)
            c = dot_product(d1, d2)
            if (s/=zero .or. c/=zero) total = total + atan2(s, c)

            ! distance to the vertex:
            angle = min(angle, atan2(norm2(cross(q,d2)), dot_product(q,v2)))

            ! distance to the edge, if the closest point of the great circle is on it:
            normal = cross(v1, v2-v1)  ! = v1 x v2
            if (dot_product(q, cross(normal,v1)) > zero .and. &
                dot_product(q, cross(v2,normal)) > zero) then
                angle = min(angle, atan2(abs(s), norm2(cross(q,normal))))
            end if

        end do

    end if

    inside = total > 10.0_wp * n * epsilon(one)

    end subroutine locate_on_sphere
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date:8/2012
!
!  Unit test routine
!
!# Output
!
!    x0,y0=  0.59999999999999998       0.59999999999999998
!    l=           1
!    m=          -1
!    dist to path=  0.40000000000000002
!
!    x0,y0=   1.5000000000000000       0.50000000000000000
!    l=          -1
!    m=           0
!    dist to path= -0.50000000000000000
!
!    x0,y0=   1.0000000000000000        0.0000000000000000
!    l=           0
!    m=           0
!    dist to path=   0.0000000000000000

    subroutine geometry_unit_test()

    implicit none

    integer   :: l,m
    real(wp)  :: x0,y0

    !a 1x1 square:
    integer,parameter :: n = 4
    real(wp),dimension(n),parameter :: x = [0.0_wp, 0.0_wp, 1.0_wp, 1.0_wp]
    real(wp),dimension(n),parameter :: y = [0.0_wp, 1.0_wp, 1.0_wp, 0.0_wp]

    x0 = 0.6_wp    !inside the path
    y0 = 0.6_wp
    call go()

    x0 = 1.5_wp    !outside the path
    y0 = 0.5_wp
    call go()

    x0 = 10.0_wp   !outside the path
    y0 = 0.0_wp
    call go()

    x0 = 1.0_wp    !on the path
    y0 = 0.0_wp
    call go()

    contains

        subroutine go()    !call locpt for the x0,y0 point, and print results
          implicit none

          real(wp) :: d

          call locpt (x0, y0, x, y, n, l, m)

          write(*,*) ''
          write(*,*) 'x0,y0=',x0,y0
          write(*,*) 'l=',l
          write(*,*) 'm=',m

          d = distance_from_point_to_path(x0, y0, x, y, n)
          write(*,*) 'dist to path=',d


        end subroutine go

    end subroutine geometry_unit_test
!*****************************************************************************************

!*****************************************************************************************
    end module geometry_module
!*****************************************************************************************
