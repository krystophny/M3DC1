module spatial_heat_source
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: heat_grid_t, read_heat_grid, sample_heat_grid, spatial_heat_grid

    type :: heat_grid_t
        real(dp) :: r0, dr, z0, dz, period
        real(dp), allocatable :: q(:, :, :)
    end type
    type(heat_grid_t), save :: spatial_heat_grid
contains
    subroutine read_heat_grid(filename, grid, status)
        character(*), intent(in) :: filename
        type(heat_grid_t), intent(out) :: grid
        integer, intent(out) :: status
        integer :: unit, nr, nz, np, j, k

        open (newunit=unit, file=filename, status='old', action='read', &
              iostat=status)
        if (status /= 0) return
        read (unit, *, iostat=status) nr, nz, np
        if (status == 0) then
            if (nr < 2 .or. nz < 2 .or. np < 1) status = 1
        end if
        if (status == 0) then
            read (unit, *, iostat=status) grid%r0, grid%dr, grid%z0, &
                grid%dz, grid%period
        end if
        if (status == 0) then
            if (.not. all(ieee_is_finite([grid%r0, grid%dr, grid%z0, &
                                          grid%dz, grid%period]))) status = 1
            if (min(grid%dr, grid%dz, grid%period) <= 0) status = 1
        end if
        if (status == 0) then
            allocate (grid%q(nr, nz, np), stat=status)
        end if
        if (status == 0) then
            do k = 1, np
                do j = 1, nz
                    read (unit, *, iostat=status) grid%q(:, j, k)
                    if (status /= 0) exit
                end do
                if (status /= 0) exit
            end do
        end if
        close (unit)
        if (status == 0) then
            if (.not. all(ieee_is_finite(grid%q))) status = 1
        end if
        if (status /= 0) then
            if (allocated(grid%q)) deallocate (grid%q)
        end if
    end subroutine

    pure subroutine sample_heat_grid(grid, r, z, phi, value, status)
        type(heat_grid_t), intent(in) :: grid
        real(dp), intent(in) :: r, z, phi
        real(dp), intent(out) :: value
        integer, intent(out) :: status
        real(dp) :: u, v, w, a, b, c, tol, q0, q1
        integer :: i, j, k, kp, nr, nz, np

        value = 0
        status = 1
        if (.not. allocated(grid%q)) return
        if (.not. all(ieee_is_finite([r, z, phi]))) return
        nr = size(grid%q, 1)
        nz = size(grid%q, 2)
        np = size(grid%q, 3)
        u = (r - grid%r0)/grid%dr
        v = (z - grid%z0)/grid%dz
        tol = 64*epsilon(u)*max(nr, nz)
        ! Reject uncovered points; only absorb roundoff at the outer edges.
        if (u < -tol .or. u > nr - 1 + tol) return
        if (v < -tol .or. v > nz - 1 + tol) return
        u = max(0.0_dp, min(real(nr - 1, dp), u))
        v = max(0.0_dp, min(real(nz - 1, dp), v))
        i = min(floor(u) + 1, nr - 1)
        j = min(floor(v) + 1, nz - 1)
        a = u - (i - 1)
        b = v - (j - 1)
        w = modulo(phi, grid%period)/grid%period*np
        k = min(floor(w) + 1, np)
        kp = mod(k, np) + 1
        c = w - (k - 1)
        q0 = (1 - b)*((1 - a)*grid%q(i, j, k) + a*grid%q(i + 1, j, k)) &
             + b*((1 - a)*grid%q(i, j + 1, k) + a*grid%q(i + 1, j + 1, k))
        q1 = (1 - b)*((1 - a)*grid%q(i, j, kp) + a*grid%q(i + 1, j, kp)) &
             + b*((1 - a)*grid%q(i, j + 1, kp) + a*grid%q(i + 1, j + 1, kp))
        value = (1 - c)*q0 + c*q1
        status = 0
    end subroutine
end module
