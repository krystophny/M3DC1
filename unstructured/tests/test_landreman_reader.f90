program test_landreman_reader
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use read_vmec
    use spatial_heat_source, only: heat_grid_t, read_heat_grid, sample_heat_grid
    implicit none
    type(heat_grid_t) :: heat
    real(dp), allocatable :: rc(:), zc(:), uc(:), vc(:), co(:), sn(:)
    real(dp) :: s, theta, phi, exact_r, exact_z, exact_b(3), exact_q
    real(dp) :: r, z, rt, zt, rp, zp, u, v, b(3), q, eg, eb, eq
    integer :: unit, status
    character(512) :: directory

    call get_command_argument(1, directory)
    vmec_filename = trim(directory)//'/vmec_out.nc'
    bloat_factor = 0
    bloat_distance = 0
    nzer_manual = -1
    nzer_factor = -1
    call process_vmec(0)
    allocate (rc(mn_mode), zc(mn_mode), uc(mn_mode_nyq), vc(mn_mode_nyq))
    allocate (co(mn_mode), sn(mn_mode))
    call read_heat_grid(trim(directory)//'/profile_heatsource_3d', heat, status)
    if (status /= 0) error stop 'heat file'
    open (newunit=unit, file=trim(directory)//'/oracle.dat', status='old')
    eg = 0
    eb = 0
    eq = 0
    do
        read (unit, *, iostat=status) s, theta, phi, exact_r, exact_z, &
            exact_b, exact_q
        if (status < 0) exit
        if (status /= 0) error stop 'oracle input'
        call zernike_evaluate(sqrt(s), mn_mode, mb, rmncz, rc)
        call zernike_evaluate(sqrt(s), mn_mode, mb, zmnsz, zc)
        co = cos(xmv*theta + xnv*phi)
        sn = sin(xmv*theta + xnv*phi)
        r = sum(rc*co)
        z = sum(zc*sn)
        rt = -sum(rc*sn*xmv)
        zt = sum(zc*co*xmv)
        rp = -sum(rc*sn*xnv)
        zp = sum(zc*co*xnv)
        call vmec_interpl(sqrt(s), mn_mode_nyq, mb_nyq, bsupumnc, uc)
        call vmec_interpl(sqrt(s), mn_mode_nyq, mb_nyq, bsupvmnc, vc)
        u = sum(uc*cos(xmv_nyq*theta + xnv_nyq*phi))
        v = sum(vc*cos(xmv_nyq*theta + xnv_nyq*phi))
        b = [u*rt + v*rp, r*v, u*zt + v*zp]
        call sample_heat_grid(heat, exact_r, exact_z, phi, q, status)
        if (status /= 0) error stop 'source coverage'
        eg = max(eg, norm2([r - exact_r, z - exact_z]))
        eb = max(eb, norm2(b - exact_b)/norm2(exact_b))
        eq = max(eq, abs(q/exact_q - 1))
    end do
    close (unit)
    print '(a,3es14.5)', 'native reader errors geometry/B/Q: ', eg, eb, eq
    if (eg > 5e-4_dp) error stop 'geometry reconstruction'
    if (eb > 3e-3_dp) error stop 'field reconstruction'
    if (eq > 2e-3_dp) error stop 'source interpolation'
end program

subroutine safestop(code)
    implicit none
    integer, intent(in) :: code
    print *, 'reader stopped with code', code
    error stop 'reader failure'
end subroutine
