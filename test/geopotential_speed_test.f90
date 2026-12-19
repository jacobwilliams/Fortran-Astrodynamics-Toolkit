!*****************************************************************************************
!>
!  Speed comparison of the different geopotential models in [[geopotential_module]].
!
!  The time to compute the acceleration is measured for various degrees (with the order equal
!  to the degree). The models are run one after the other, for a number of rounds,
!  and the fastest time for each one is used, to reduce the effect of anything
!  else that the computer is doing.
!
!  The accuracy is also checked, by comparing to the normalized Pines model.
!
!@note This should be run with an optimized build:
!      `fpm test geopotential_speed_test --profile release`
!
!@note This requires the `GGM03C.GEO` gravity file.

program geopotential_speed_test

    use fortran_astrodynamics_toolkit, wp => fat_wp
    use iso_fortran_env, only: int64

    implicit none

    type :: model_container
        class(geopotential_model),allocatable :: g
        character(len=16) :: name = ''
        integer  :: max_degree = 0     !! maximum degree to use for this model
        integer  :: n_repeat = 0       !! number of times to repeat the points in each round
        real(wp) :: best = huge(1.0_wp) !! best time [sec]
        real(wp) :: err = 0.0_wp       !! maximum relative error
    end type model_container

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO' !! gravity coefficient file
    integer,dimension(10),parameter :: degrees = [2,4,8,16,30,50,70,100,140,360] !! the degrees to run
    integer,parameter  :: n_points = 100       !! number of points
    integer,parameter  :: n_rounds = 7         !! number of rounds
    real(wp),parameter :: min_time = 2.0e-3_wp !! minimum time to measure in each round [sec]
    real(wp),parameter :: tol = 1.0e-11_wp     !! relative accuracy tolerance

    type(model_container),dimension(5) :: models
    real(wp),dimension(3,n_points) :: r          !! points to compute (body-fixed) [km]
    real(wp),dimension(3,n_points) :: a          !! accelerations [km/s^2]
    real(wp),dimension(3,n_points) :: a_expected !! accelerations from the normalized Pines model
    real(wp),dimension(size(models),size(degrees)) :: times !! [microseconds], or -1 if not computed
    real(wp),dimension(size(models),size(degrees)) :: errs  !! relative errors
    integer  :: i,j,k,n
    logical  :: status_ok
    real(wp) :: dt,sinlat,lon
    character(len=*),parameter :: header_format = '(A7,5(1X,A16))'

    allocate(geopotential_model_normalized_pines :: models(1)%g)
    allocate(geopotential_model_kuga_carrara     :: models(2)%g)
    allocate(geopotential_model_lear             :: models(3)%g)
    allocate(geopotential_model_pines            :: models(4)%g)
    allocate(geopotential_model_mueller          :: models(5)%g)
    models%name = [character(len=16) :: 'Normalized Pines','Kuga/Carrara','Lear','Pines','Mueller']
    models%max_degree = [360,360,140,140,50] ! the others use unnormalized coefficients

    ! points all over the sphere, including the poles, from 400 to 2000 km altitude:
    do i = 1, n_points
        sinlat = -1.0_wp + 2.0_wp*real(i-1,wp)/real(n_points-1,wp)
        lon    = 2.4_wp*real(i,wp)
        r(:,i) = (6778.0_wp + 16.0_wp*modulo(37*i,n_points)) * &
                 [sqrt(1.0_wp-sinlat**2)*cos(lon), sqrt(1.0_wp-sinlat**2)*sin(lon), sinlat]
    end do

    times = -1.0_wp
    errs  = 0.0_wp

    do k = 1, size(degrees)

        n = degrees(k)

        do j = 1, size(models)
            models(j)%best = huge(1.0_wp)
            if (n > models(j)%max_degree) cycle
            call models(j)%g%initialize(gravfile,n,n,status_ok)
            if (.not. status_ok) error stop 'error reading the gravity file'

            ! get the results:
            call run(models(j)%g,n,1,dt)
            if (j==1) a_expected = a
            errs(j,k) = maxval(norm2(a-a_expected,dim=1)/norm2(a_expected,dim=1))
            if (.not. all(norm2(a-a_expected,dim=1) <= tol*norm2(a_expected,dim=1))) then
                write(*,*) trim(models(j)%name),n,errs(j,k)
                error stop 'geopotential_speed_test failed: the models do not agree'
            end if

            ! find how many times it has to be repeated:
            models(j)%n_repeat = 1
            do
                call run(models(j)%g,n,models(j)%n_repeat,dt)
                if (dt >= min_time) exit
                models(j)%n_repeat = 2*models(j)%n_repeat
            end do
        end do

        do i = 1, n_rounds
            do j = 1, size(models)
                if (n > models(j)%max_degree) cycle
                call run(models(j)%g,n,models(j)%n_repeat,dt)
                models(j)%best = min(models(j)%best, dt/real(models(j)%n_repeat*n_points,wp))
            end do
        end do

        do j = 1, size(models)
            if (n <= models(j)%max_degree) times(j,k) = models(j)%best * 1.0e6_wp
        end do

    end do

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' geopotential_speed_test'
    write(*,*) '---------------'

    call write_table('Time to compute the acceleration [microseconds]',times)
    call write_table('Time relative to the normalized Pines model',times/spread(times(1,:),1,size(models)))
    call write_table('Maximum relative error (compared to the normalized Pines model)',errs,scientific=.true.)

    contains

    subroutine run(g,n,n_repeat,dt)
        !! compute the acceleration at all the points
        class(geopotential_model),intent(inout) :: g
        integer,intent(in)   :: n        !! degree and order
        integer,intent(in)   :: n_repeat !! number of times to do this
        real(wp),intent(out) :: dt       !! elapsed time [sec]
        integer :: i,j
        integer(int64) :: t1,t2,rate
        call system_clock(t1,rate)
        do j = 1, n_repeat
            do i = 1, n_points
                call g%get_acc(r(:,i),n,n,a(:,i))
            end do
        end do
        call system_clock(t2)
        dt = real(t2-t1,wp)/real(rate,wp)
    end subroutine run

    subroutine write_table(title,vals,scientific)
        character(len=*),intent(in) :: title
        real(wp),dimension(:,:),intent(in) :: vals
        logical,intent(in),optional :: scientific
        character(len=16),dimension(size(models)) :: strs
        integer :: j,k
        write(*,*) ''
        write(*,*) title//':'
        write(*,*) ''
        write(*,header_format) 'degree',(adjustr(models(j)%name),j=1,size(models))
        do k = 1, size(degrees)
            do j = 1, size(models)
                if (times(j,k) < 0.0_wp) then
                    strs(j) = adjustr('              --')
                else if (present(scientific)) then
                    write(strs(j),'(ES16.1)') vals(j,k)
                else
                    write(strs(j),'(F16.3)') vals(j,k)
                end if
            end do
            write(*,'(I7,5(1X,A16))') degrees(k),strs
        end do
    end subroutine write_table

end program geopotential_speed_test
!*****************************************************************************************
