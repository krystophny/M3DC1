program test_spatial_heat_source
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use spatial_heat_source, only: heat_grid_t, read_heat_grid, sample_heat_grid
    implicit none
    type(heat_grid_t) :: grid
    integer :: unit, i, j, k, status
    real(dp) :: row(3), r, z, phi, value, expected
    real(dp), parameter :: pi = acos(-1.0_dp)

    ! Independent trilinear oracle, including negative heating and the seam.
    open (newunit=unit, file='heat_test.dat', status='replace')
    write (unit, *) 3, 3, 4
    write (unit, *) 1.0_dp, 0.5_dp, -1.0_dp, 1.0_dp, 2*pi
    do k = 0, 3
        do j = 0, 2
            do i = 0, 2
                r = 1 + 0.5_dp*i
                z = -1 + real(j, dp)
                row(i + 1) = -7 + 2*r + 3*z + r*z + 4*cos(k*pi/2)
            end do
            write (unit, *) row
        end do
    end do
    close (unit)
    call read_heat_grid('heat_test.dat', grid, status)
    if (status /= 0) error stop 'read'
    do k = -4, 4
        phi = 2*pi*k + 7*pi/4
        r = 1.37_dp
        z = -0.26_dp
        expected = -7 + 2*r + 3*z + r*z + 2
        call sample_heat_grid(grid, r, z, phi, value, status)
        if (status /= 0) error stop 'sample'
        if (abs(value - expected) > 2e-13_dp) error stop 'periodic oracle'
    end do
    call sample_heat_grid(grid, 2.0_dp, 1.0_dp, 0.0_dp, value, status)
    if (status /= 0 .or. abs(value - 6) > 2e-13_dp) error stop 'edge'
    call sample_heat_grid(grid, 0.99_dp, 0.0_dp, 0.0_dp, value, status)
    if (status == 0) error stop 'uncovered source accepted'
    ! A manufactured steady pressure p=10-R^2-Z^2 has laplacian -6.
    ! With uniform n=1 and kappat=.2, Q=1.2, with no Gamma rescaling.
    grid%q = 1.2_dp
    call sample_heat_grid(grid, 1.3_dp, 0.2_dp, 0.3_dp, value, status)
    if (status /= 0 .or. abs(value - 0.2_dp*6) > 2e-13_dp) &
        error stop 'constant source'
    open (newunit=unit, file='heat_test.dat', status='replace')
    write (unit, *) 1, 3, 4
    close (unit)
    call read_heat_grid('heat_test.dat', grid, status)
    if (status == 0) error stop 'invalid grid accepted'
    open (newunit=unit, file='heat_test.dat', status='old')
    close (unit, status='delete')
    print *, 'PASS: signed source, trilinear oracle, periodic seam, bounds'
end program
