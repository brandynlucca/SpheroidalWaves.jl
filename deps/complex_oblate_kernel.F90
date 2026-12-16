#include "precision.inc"

! ---------------------------------------------------------------------------
! Modified Source Notice
! ---------------------------------------------------------------------------
! This file is a modified derivative of the original `complex_oblate_swf.f90`
! implementation developed by Arnie Lee Van Buren
! (Mathieu and Spheroidal Wave Functions project).
!
! Original upstream source:
!   https://github.com/MathieuandSpheroidalWaveFunctions/complex_oblate_swf
!
! Original complex_oblate_swf: Copyright (c) 2021 Arnie Lee Van Buren, MIT License.
!   See deps/licenses/MSWF-LICENSE.txt.
! Modifications: Copyright (c) 2026 Brandyn M. Lucca, GPL-3.0. See LICENSE.
!
! Local modifications in this copy:
!   1) Added local `complex_oblate_parameters` module defaults with debug/warn/output disabled.
!   2) Retained in-memory callable API (`coblfcn`) for integration use.
!   3) Cache Legendre polynomials (pleg_cache) and Gauss-Legendre quadrature
!      (gauss_cache) to avoid recomputation on repeated calls.
!   4) Use these caches in the main coblfcn kernel.
!   5) Retained upstream attribution; numerical corrections are noted below.
!   6) Include derivative convergence in angular truncation and stabilize
!      Legendre endpoint factors.
!   7) Preserve the complex parameter in second-kind origin values/derivatives.
!
! Modified by: Brandyn M. Lucca; October 2026
! Note: This file is NOT a pristine upstream copy.
! ---------------------------------------------------------------------------

#ifdef SWF_PRECISION_MPFR
module complex_oblate_parameters_mpfr
    use spheroidal_precision_mpfr
#else
module complex_oblate_parameters
#ifdef SWF_PRECISION_QUAD
    use spheroidal_precision_quad
#else
    use spheroidal_precision_double
#endif
#endif
    implicit none
    integer, parameter :: knd = sw_kind
    integer, parameter :: knd1 = sw_kind
    logical, parameter :: debug = .false.
    logical, parameter :: warn = .false.
    logical, parameter :: output = .false.
    logical, parameter :: suffix = .false.
end module

#ifdef SWF_PRECISION_MPFR
module complex_oblate_swf_mpfr
#else
module complex_oblate_swf
#endif
 use, intrinsic :: iso_fortran_env, only: int64
#ifdef SWF_PRECISION_MPFR
 use complex_oblate_parameters_mpfr
#else
 use complex_oblate_parameters
#endif
 implicit none

 integer, parameter :: pleg_cache_slots = 48

 integer(int64), save :: auxiliary_cache_limit_bytes = 67108864_int64
!$omp threadprivate(auxiliary_cache_limit_bytes)

 type :: pleg_cache_entry
   integer(int64) :: bytes = 0_int64
   logical :: valid = .false.
   integer :: m = -1
   integer :: iopd = -1
   integer :: narg = 0
   integer :: maxt = 0
   integer :: maxp = 0
   integer :: lim = 0
   integer :: ndec = 0
   integer :: nex = 0
   SW_REAL, allocatable :: barg(:)
   SW_REAL, allocatable :: pr(:,:), pdr(:,:)
   SW_REAL, allocatable :: pdnorm(:), pnorm(:)
   integer, allocatable :: ipdnorm(:), ipnorm(:)
   SW_REAL, allocatable :: alpha(:), beta(:), gamma(:)
   SW_REAL, allocatable :: coefa(:), coefb(:), coefc(:), coefd(:), coefe(:)
 end type

 type :: gauss_cache_entry
   integer(int64) :: bytes = 0_int64
   logical :: valid = .false.
   integer :: ndec = 0
   integer :: n = 0
   SW_REAL, allocatable :: x(:), w(:)
 end type

 type(pleg_cache_entry), save :: pleg_cache(pleg_cache_slots)
 type(gauss_cache_entry), save :: gauss_cache
 integer, save :: pleg_cache_next = 1
!$omp threadprivate(pleg_cache, gauss_cache)
!$omp threadprivate(pleg_cache_next)

 contains

  logical function add_cache_bytes(bytes, element_bytes, rows, columns) result(fits)
    integer(int64), intent(inout) :: bytes
    integer(int64), intent(in) :: element_bytes
    integer, intent(in) :: rows
    integer, optional, intent(in) :: columns
    integer(int64) :: count, row_bytes, available
    fits = .false.
    if(bytes<0.or.bytes>auxiliary_cache_limit_bytes.or.element_bytes<=0.or.rows<0) return
    count = 1_int64
    if(present(columns)) count = int(columns,int64)
    if(count<0) return
    available = auxiliary_cache_limit_bytes-bytes
    if(int(rows,int64)>available/element_bytes) return
    row_bytes = int(rows,int64)*element_bytes
    if(row_bytes>0) then
      if(count>available/row_bytes) return
    end if
    bytes = bytes+row_bytes*count
    fits = .true.
  end function

  logical function reserve_cache_bytes(requested) result(fits)
    integer(int64), intent(in) :: requested
    integer(int64) :: retained
    integer :: slot
    fits = .false.
    if(requested<0.or.requested>auxiliary_cache_limit_bytes) return
    retained = gauss_cache%bytes+sum(pleg_cache%bytes)
    if(retained>auxiliary_cache_limit_bytes-requested) then
      do slot=1,pleg_cache_slots
        call clear_pleg_cache_slot(slot)
      end do
      if(allocated(gauss_cache%x)) deallocate(gauss_cache%x)
      if(allocated(gauss_cache%w)) deallocate(gauss_cache%w)
      gauss_cache%bytes = 0_int64
      gauss_cache%valid = .false.
    end if
    fits = .true.
  end function

  logical function cache_real_equal(a, b)
    SW_REAL, intent(in) :: a, b
    cache_real_equal = sw_cache_equal(a,b)
  end function

  logical function cache_real_vector_equal(a, b, n)
    SW_REAL, intent(in) :: a(:), b(:)
    integer, intent(in) :: n
    integer :: i
    cache_real_vector_equal = .false.
    if(size(a) < n .or. size(b) < n) return
    do i = 1, n
      if(.not. cache_real_equal(a(i), b(i))) return
    end do
    cache_real_vector_equal = .true.
  end function

  subroutine clear_pleg_cache_slot(idx)
    integer, intent(in) :: idx
    pleg_cache(idx)%bytes = 0_int64
    pleg_cache(idx)%valid = .false.
    pleg_cache(idx)%m = -1
    pleg_cache(idx)%iopd = -1
    pleg_cache(idx)%narg = 0
    pleg_cache(idx)%maxt = 0
    pleg_cache(idx)%maxp = 0
    pleg_cache(idx)%lim = 0
    pleg_cache(idx)%ndec = 0
    pleg_cache(idx)%nex = 0
    if(allocated(pleg_cache(idx)%barg)) deallocate(pleg_cache(idx)%barg)
    if(allocated(pleg_cache(idx)%pr)) deallocate(pleg_cache(idx)%pr)
    if(allocated(pleg_cache(idx)%pdr)) deallocate(pleg_cache(idx)%pdr)
    if(allocated(pleg_cache(idx)%pdnorm)) deallocate(pleg_cache(idx)%pdnorm)
    if(allocated(pleg_cache(idx)%pnorm)) deallocate(pleg_cache(idx)%pnorm)
    if(allocated(pleg_cache(idx)%ipdnorm)) deallocate(pleg_cache(idx)%ipdnorm)
    if(allocated(pleg_cache(idx)%ipnorm)) deallocate(pleg_cache(idx)%ipnorm)
    if(allocated(pleg_cache(idx)%alpha)) deallocate(pleg_cache(idx)%alpha)
    if(allocated(pleg_cache(idx)%beta)) deallocate(pleg_cache(idx)%beta)
    if(allocated(pleg_cache(idx)%gamma)) deallocate(pleg_cache(idx)%gamma)
    if(allocated(pleg_cache(idx)%coefa)) deallocate(pleg_cache(idx)%coefa)
    if(allocated(pleg_cache(idx)%coefb)) deallocate(pleg_cache(idx)%coefb)
    if(allocated(pleg_cache(idx)%coefc)) deallocate(pleg_cache(idx)%coefc)
    if(allocated(pleg_cache(idx)%coefd)) deallocate(pleg_cache(idx)%coefd)
    if(allocated(pleg_cache(idx)%coefe)) deallocate(pleg_cache(idx)%coefe)
  end subroutine

  integer function find_pleg_cache(m, iopd, ndec, nex, barg, narg, maxt, lim, maxp)
    integer, intent(in) :: m, iopd, ndec, nex, narg, maxt, lim, maxp
    SW_REAL, intent(in) :: barg(:)
    integer :: i
    find_pleg_cache = 0
    do i = 1, pleg_cache_slots
      if(.not. pleg_cache(i)%valid) cycle
      if(pleg_cache(i)%m /= m) cycle
      if(pleg_cache(i)%iopd /= iopd) cycle
      if(pleg_cache(i)%ndec /= ndec) cycle
      if(pleg_cache(i)%nex /= nex) cycle
      if(pleg_cache(i)%narg /= narg) cycle
      if(pleg_cache(i)%maxt /= maxt) cycle
      if(pleg_cache(i)%lim < lim) cycle
      if(pleg_cache(i)%maxp < maxp) cycle
      if(.not. cache_real_vector_equal(pleg_cache(i)%barg, barg, narg)) cycle
      find_pleg_cache = i
      return
    end do
  end function

  subroutine store_pleg_cache(m, iopd, ndec, nex, barg, narg, maxt, lim, maxp, pr, pdr, pdnorm, ipdnorm, pnorm, &
      & ipnorm, alpha, beta, gamma, coefa, coefb, coefc, coefd, coefe)
    integer, intent(in) :: m, iopd, ndec, nex, narg, maxt, lim, maxp
    SW_REAL, intent(in) :: barg(maxt), pr(maxt, maxp), pdr(maxt, maxp), pdnorm(maxt), pnorm(maxt), alpha(maxp), &
      & beta(maxp), gamma(maxp), coefa(maxp), coefb(maxp), coefc(maxp), coefd(maxp), coefe(maxp)
    integer, intent(in) :: ipdnorm(maxt), ipnorm(maxt)
    integer :: idx
    integer(int64) :: requested_bytes, real_bytes, integer_bytes
    requested_bytes = 0_int64
    real_bytes = sw_real_bytes()
    integer_bytes = storage_size(1)/8
    if(.not.add_cache_bytes(requested_bytes,real_bytes,narg)) return
    if(.not.add_cache_bytes(requested_bytes,2*real_bytes,maxt,lim)) return
    if(.not.add_cache_bytes(requested_bytes,2*real_bytes+2*integer_bytes,maxt)) return
    if(.not.add_cache_bytes(requested_bytes,8*real_bytes,lim)) return
    if(.not.reserve_cache_bytes(requested_bytes)) return
    idx = find_pleg_cache(m, iopd, ndec, nex, barg, narg, maxt, lim, maxp)
    if(idx == 0) then
      idx = 1
      do while(idx <= pleg_cache_slots)
        if(.not. pleg_cache(idx)%valid) exit
        idx = idx + 1
      end do
      if(idx > pleg_cache_slots) then
        idx = pleg_cache_next
        pleg_cache_next = pleg_cache_next + 1
        if(pleg_cache_next > pleg_cache_slots) pleg_cache_next = 1
      end if
    end if
    call clear_pleg_cache_slot(idx)
    allocate(pleg_cache(idx)%barg(narg))
    allocate(pleg_cache(idx)%pr(maxt, lim))
    allocate(pleg_cache(idx)%pdr(maxt, lim))
    allocate(pleg_cache(idx)%pdnorm(maxt))
    allocate(pleg_cache(idx)%pnorm(maxt))
    allocate(pleg_cache(idx)%ipdnorm(maxt))
    allocate(pleg_cache(idx)%ipnorm(maxt))
    allocate(pleg_cache(idx)%alpha(lim))
    allocate(pleg_cache(idx)%beta(lim))
    allocate(pleg_cache(idx)%gamma(lim))
    allocate(pleg_cache(idx)%coefa(lim))
    allocate(pleg_cache(idx)%coefb(lim))
    allocate(pleg_cache(idx)%coefc(lim))
    allocate(pleg_cache(idx)%coefd(lim))
    allocate(pleg_cache(idx)%coefe(lim))
    pleg_cache(idx)%bytes = requested_bytes
    pleg_cache(idx)%valid = .true.
    pleg_cache(idx)%m = m
    pleg_cache(idx)%iopd = iopd
    pleg_cache(idx)%narg = narg
    pleg_cache(idx)%maxt = maxt
    pleg_cache(idx)%maxp = maxp
    pleg_cache(idx)%lim = lim
    pleg_cache(idx)%ndec = ndec
    pleg_cache(idx)%nex = nex
    pleg_cache(idx)%barg(1:narg) = barg(1:narg)
    pleg_cache(idx)%pr = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%pdr = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%alpha = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%beta = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%gamma = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%coefa = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%coefb = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%coefc = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%coefd = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%coefe = SW_LITERAL(0.0_knd,"0.0")
    pleg_cache(idx)%pr(1:maxt, 1:lim) = pr(1:maxt, 1:lim)
    pleg_cache(idx)%pdr(1:maxt, 1:lim) = pdr(1:maxt, 1:lim)
    pleg_cache(idx)%pdnorm(1:maxt) = pdnorm(1:maxt)
    pleg_cache(idx)%pnorm(1:maxt) = pnorm(1:maxt)
    pleg_cache(idx)%ipdnorm(1:maxt) = ipdnorm(1:maxt)
    pleg_cache(idx)%ipnorm(1:maxt) = ipnorm(1:maxt)
    pleg_cache(idx)%alpha(1:lim) = alpha(1:lim)
    pleg_cache(idx)%beta(1:lim) = beta(1:lim)
    pleg_cache(idx)%gamma(1:lim) = gamma(1:lim)
    pleg_cache(idx)%coefa(1:lim) = coefa(1:lim)
    pleg_cache(idx)%coefb(1:lim) = coefb(1:lim)
    pleg_cache(idx)%coefc(1:lim) = coefc(1:lim)
    pleg_cache(idx)%coefd(1:lim) = coefd(1:lim)
    pleg_cache(idx)%coefe(1:lim) = coefe(1:lim)
  end subroutine

  subroutine pleg_cached(m, lim, maxp, limcsav, iopd, ndec, nex, barg, narg, maxt, pr, pdr, pdnorm, ipdnorm, &
      & pnorm, ipnorm, alpha, beta, gamma, coefa, coefb, coefc, coefd, coefe)
    integer, intent(in) :: m, lim, maxp, iopd, ndec, nex, narg, maxt
    integer, intent(inout) :: limcsav
    SW_REAL, intent(inout) :: barg(maxt)
    SW_REAL, intent(out) :: pr(maxt, maxp), pdr(maxt, maxp), pdnorm(maxt), pnorm(maxt)
    SW_REAL, intent(inout) :: alpha(maxp), beta(maxp), gamma(maxp), coefa(maxp), coefb(maxp), &
      & coefc(maxp), coefd(maxp), coefe(maxp)
    integer, intent(out) :: ipdnorm(maxt), ipnorm(maxt)
    integer :: idx
    idx = find_pleg_cache(m, iopd, ndec, nex, barg, narg, maxt, lim, maxp)
    if(idx /= 0) then
      call load_pleg_cache(idx, maxt, narg, lim, maxp, barg, pr, pdr, pdnorm, ipdnorm, pnorm, ipnorm, alpha, &
      & beta, gamma, coefa, coefb, coefc, coefd, coefe)
      ! Restore the two coefficient entries needed beyond the cached ratio prefix.
      call pleg_coefficients(m,lim+1,lim+2,maxp,alpha,beta,gamma,coefa,coefb,coefc,coefd,coefe)
      limcsav = max(limcsav, lim)
      return
    end if
        call pleg(m, lim, maxp, limcsav, iopd, ndec, nex, barg, narg, maxt, pr, pdr, pdnorm, ipdnorm, pnorm, &
      & ipnorm, alpha, beta, gamma, coefa, coefb, coefc, coefd, coefe)
    call store_pleg_cache(m, iopd, ndec, nex, barg, narg, maxt, lim, maxp, pr, pdr, pdnorm, ipdnorm, pnorm, &
      & ipnorm, alpha, beta, gamma, coefa, coefb, coefc, coefd, coefe)
  end subroutine

  subroutine load_pleg_cache(idx, maxt, narg, lim, maxp, barg, pr, pdr, pdnorm, ipdnorm, pnorm, ipnorm, alpha, &
      & beta, gamma, coefa, coefb, coefc, coefd, coefe)
    integer, intent(in) :: idx, maxt, narg, lim, maxp
    SW_REAL, intent(out) :: barg(maxt), pr(maxt, maxp), pdr(maxt, maxp), pdnorm(maxt), pnorm(maxt)
    SW_REAL, intent(inout) :: alpha(maxp), beta(maxp), gamma(maxp), coefa(maxp), coefb(maxp), &
      & coefc(maxp), coefd(maxp), coefe(maxp)
    integer, intent(out) :: ipdnorm(maxt), ipnorm(maxt)
    barg(1:narg) = pleg_cache(idx)%barg(1:narg)
    pr(1:maxt, 1:lim) = pleg_cache(idx)%pr(1:maxt, 1:lim)
    pdr(1:maxt, 1:lim) = pleg_cache(idx)%pdr(1:maxt, 1:lim)
    pdnorm(1:maxt) = pleg_cache(idx)%pdnorm(1:maxt)
    ipdnorm(1:maxt) = pleg_cache(idx)%ipdnorm(1:maxt)
    pnorm(1:maxt) = pleg_cache(idx)%pnorm(1:maxt)
    ipnorm(1:maxt) = pleg_cache(idx)%ipnorm(1:maxt)
    alpha(1:lim) = pleg_cache(idx)%alpha(1:lim)
    beta(1:lim) = pleg_cache(idx)%beta(1:lim)
    gamma(1:lim) = pleg_cache(idx)%gamma(1:lim)
    coefa(1:lim) = pleg_cache(idx)%coefa(1:lim)
    coefb(1:lim) = pleg_cache(idx)%coefb(1:lim)
    coefc(1:lim) = pleg_cache(idx)%coefc(1:lim)
    coefd(1:lim) = pleg_cache(idx)%coefd(1:lim)
    coefe(1:lim) = pleg_cache(idx)%coefe(1:lim)
  end subroutine

  subroutine pleg_coefficients(m, first, last, maxp, alpha, beta, gamma, coefa, coefb, coefc, coefd, coefe)
    integer, intent(in) :: m, first, last, maxp
    SW_REAL, intent(inout) :: alpha(maxp), beta(maxp), gamma(maxp), coefa(maxp), coefb(maxp), &
      & coefc(maxp), coefd(maxp), coefe(maxp)
    integer :: j, mm1, mm2, msqp1, n, n2, n2p3, n2p1, n2m1, nmmm2, nmmm1, npmm1, npm, npmp1, npmp2
    SW_REAL :: an2tnp1, anden1, anden2
    mm1 = m - 1
    mm2 = m - 2
    msqp1 = 2 * m * m + 1
    do j = max(3,first), min(last,maxp)
      n = m + j - 3
      n2 = n + n
      n2p3 = n2 + 3
      n2p1 = n2 + 1
      n2m1 = n2 - 1
      nmmm2 = n - mm2
      nmmm1 = n - mm1
      npmm1 = n + mm1
      npm = n + m
      npmp1 = n + m + 1
      npmp2 = npmp1 + 1
      an2tnp1 = 2 * n * SW_CONVERT_REAL(n + 1, knd)
      anden1 = nmmm2 * SW_CONVERT_REAL(nmmm1, knd)
      anden2 = n2m1 * anden1
      alpha(j) = SW_CONVERT_REAL(n2p3, knd) * n2p1 / anden1
      beta(j) = SW_CONVERT_REAL(n2p1, knd) * (SW_CONVERT_REAL(msqp1, knd) - an2tnp1) / anden2
      gamma(j) = -SW_CONVERT_REAL(n2p3, knd) * SW_CONVERT_REAL(npm, knd) * SW_CONVERT_REAL(npmm1, knd) / anden2
      coefa(j) = -SW_CONVERT_REAL(npmp2, knd) / SW_CONVERT_REAL(nmmm1, knd)
      coefb(j) = SW_CONVERT_REAL(n2p3, knd) * (n + 2) / anden1
      coefc(j) = -SW_CONVERT_REAL(npmp1, knd) * npmp2 / anden1
      coefd(j) = SW_CONVERT_REAL(npmp1, knd) / SW_CONVERT_REAL(nmmm2, knd)
      coefe(j) = -SW_CONVERT_REAL(n + 1, knd) * n2p3 / anden1
    end do
    if(maxp >= 3) gamma(3) = SW_LITERAL(0.0e0_knd,"0.0e0")
    if(maxp >= 4) gamma(4) = SW_LITERAL(0.0e0_knd,"0.0e0")
  end subroutine pleg_coefficients

  subroutine gauss_cached(ndec, n, x, w)
    integer, intent(in) :: ndec, n
    SW_REAL, intent(out) :: x(n), w(n)
    integer(int64) :: requested_bytes, real_bytes
    if(gauss_cache%valid) then
      if(gauss_cache%ndec == ndec .and. gauss_cache%n == n) then
        x(1:n) = gauss_cache%x(1:n)
        w(1:n) = gauss_cache%w(1:n)
        return
      end if
      if(allocated(gauss_cache%x)) deallocate(gauss_cache%x)
      if(allocated(gauss_cache%w)) deallocate(gauss_cache%w)
      gauss_cache%bytes = 0_int64
      gauss_cache%valid = .false.
    end if
        call gauss(n, ndec, x, w)
    requested_bytes = 0_int64
    real_bytes = sw_real_bytes()
    if(.not.add_cache_bytes(requested_bytes,2*real_bytes,n)) return
    if(.not.reserve_cache_bytes(requested_bytes)) return
    allocate(gauss_cache%x(n))
    allocate(gauss_cache%w(n))
    gauss_cache%bytes = requested_bytes
    gauss_cache%valid = .true.
    gauss_cache%ndec = ndec
    gauss_cache%n = n
    gauss_cache%x(1:n) = x(1:n)
    gauss_cache%w(1:n) = w(1:n)
  end subroutine

!

    subroutine coblfcn(c, m, lnum, ioprad, x, iopang, iopnorm, narg, arg, &
                       r1c, ir1e, r1dc, ir1de, r2c, ir2e, r2dc, ir2de, naccr, &
                       s1c, is1e, s1dc, is1de, naccs, naccds, eigout)
    integer :: jnebmax, jnenmax, kindd, kindq, maxd, maxdr, maxe, maxe2, maxint, maxj
    integer :: maxlp, maxm, maxmp, maxn, maxp, maxpdr, maxq, maxt, minacc, minc
    integer :: mmin, mnum, nbp, ndec, neta, nex, ngau, nstep1, nstep2, nstep3

!      version 1.08 May 2021
!
!  subroutine version of the fortran program coblfcn developed over 6 years
!  ago by arnie lee van buren and updated several times since then. For more
!  information see the GitHub repository:
!  GitHub.com/MathieuandSpheroidalWaveFunctions/complex_oblate_swf. Especially
!  see the readme file and example input and output files. A description of the
!  methods used in coblfcn is provided in the manuscript 'Calculation of oblate
!  spheroidal wave functions with complex argument,' available at arXiv.org,
!  identifier 2009.01618, August 2020.
!
!  purpose:     To calculate the first and second kind oblate radial
!               functions r1 and r2 and their first derivatives with
!               respect to the radial coordinate x for a given value of
!               the complex size parameter c and the order m and for a
!               specified number lnum of values for the degree l = m,
!               m+1, ...,m+lnum-1.
!               To calculate the first kind oblate angular functions
!               s1 and their first derivatives with respect to the
!               angle coordinate eta for a given value of c and m and
!               for a specified number of degrees l = m, m+1,..., m+lnum-1
!
!  Coblfcn can be run in double precision, quadruple precision or a hybrid
!  where the Bouwkamp procedure to refine the eigenvalues is run in quadruple
!  precision while the remainder of the calculations are performed in double
!  precision. In the latter case, coblfcn switches to quadruple precision for
!  the Bouwkamp procedure whenever double precision fails to provide highly
!  accurate eigenvalues. See the discussion below about when to choose which
!  arithmetic.The choice is set in the module param provided in the github
!  repository. If this is not available, then create param as follows:
!    module param
!    integer, parameter :: knd = selected_real_kind(16)
!    integer, parameter :: knd1 = selected_real_kind(16)
!    logical, parameter :: debug = .true.
!    logical, parameter :: warn = .true.
!    logical, parameter :: output = .true.
!    logical, parameter :: suffix = .true.
!    end module param
!  Set the value of knd in the parenthesis to either 8 for double precision
!  or 16 for quadruple precision arithmetic. Set the value of knd1 to that used
!  for the Bouwkamp procedure. Note that if knd = 16, knd1 should also be 16. The
!  logicals in param are described below in the discussion of the output files.
!
!  Coblfcn provides good results over reasonable ranges of input parameters. A
!  description of the expected accuracy of coblfcn is given in the readme file.
!  Coblfcn provides function values for c complex = real(c) + i aimag(c) = cr + i ci,
!  where the imaginary part ci often accounts for losses in wave propagation.
!  Ci is assumed positive in coblfcn. If the user has a negative value for ci,
!  just run coblfcn with ci positive instead and take the complex conjugate of
!  the results, including the function values, eigenvalues, expansion coefficients,
!  and normalization factors.
!
!     Input and Output
!
!    Input and output parameters from the subroutine call statement are
!    defined below:
!
!          c      : desired complex value of the size parameter (= kd/2,
!                   where k is the complex wavenumber and d is the
!                   interfocal length) [complex(knd)]
!
!          m      : desired value for the order m (integer)
!
!          lnum   : number of values desired for the degree l (integer)
!                   if lnum is less than 2*(real(c)+aimag(c))/pi it
!                   should chosen to be an even integer.
!          ioprad : (integer)
!                 : =0 if radial functions are not computed
!                 : =1 if radial functions of only the first
!                      kind and their first derivatives are
!                      computed
!                 : =2 if radial functions of both kinds and
!                      their first derivatives are computed
!
!          x      : value of the radial coordinate x (a nominal value of
!                   10.0d0 or 10.0q0 can be entered for x if ioprad
!                   = 0) [real(knd)]
!
!          iopang : (integer)
!                 : =0 if angular functions are not computed
!                 : =1 if angular functions of the first kind
!                      are computed
!                 : =2 if angular functions of the first kind and
!                      their first derivatives are computed
!
!          iopnorm: (integer)
!                 : =0 if not scaled. The angular functions have
!                      the same norm as the corresponding associated
!                      Legendre function [i.e., we use the Meixner
!                      -Schafke normalization scheme.] This norm
!                      becomes very large as m becomes large. The
!                      angular functions are computed below as
!                      a characteristic and an exponent to avoid
!                      overflow.
!                 : =1 if angular functions of the first kind
!                      (and their first derivatives if computed)
!                      are scaled by the square root of the
!                      normalization of the corresponding
!                      associated Legendre function. The resulting
!                      scaled angular functions have unity norm.
!                      This is very useful since it removes the
!                      need to calculate a normalization factor
!                      when using the angular function values given
!                      here. It also eliminates any chance for
!                      overflow when the characteristics and exponents
!                      are combined to form the angular functions.
!
!          narg   : number of values of the angular coordinate eta for
!                   which angular functions are calculated (integer)
!
!          arg:     vector containing the values of eta for which
!                   angular functions are desired [real(knd)]
!
!          r1c   :  vectors of length lnum containing the complex
!          r1dc     characteristics for the radial functions of the
!                   first kind r1 and their first derivatives [complex(knd)]
!
!          ir1e   : integer vectors of length lnum containing the
!          ir1de    exponents corresponding to r1c and r1dc
!
!          r2c    : vectors of length lnum containing the complex
!          r2dc     characteristics for the radial functions of the
!                   second kind r2 and their first derivatives [complex(knd)]
!
!          ir2e   : integer vectors of length lnum containing the
!          ir2de    exponents corresponding to r2c and r2dc
!
!          naccr  : integer vector of length lnum containing the estimated
!                   accuracy of the radial functions
!
!          s1c,   : two-dimensional arrays s1c(lnum,narg) and
!          s1dc     s1dc(lnum,narg) that contain narg calculated
!                   complex characteristics for the angular functions
!                   and their first derivatives for each of the lnum
!                   values of l [complex(knd)]
!                   For example, s1c(10,1) is the characteristic
!                   of the angular function for l = m + 10 -1 and
!                   the first value of eta given by arg(1)
!
!          is1e,  : integer arrays is1e(lnum,narg) and is1de(lnum,narg)
!          is1de    containing the exponents corresponding to s1c and
!                   s1dc
!
!          naccs  : two-dimensional array naccs(lnum,narg) containing
!                   narg estimated accuracy values for the angular functions
!                   for each of the lnum values of l
!
!          naccds : two-dimensional array naccds(lnum,narg) containing
!                   narg estimated accuracy values for the first derivatives
!                   of the angular functions for each of the lnum values of l
!
!     Output files
!
!  Coblfcn offers several several output files: Fort.20 and fort.30
!  list the calculated radial and angular functions. Fort.40 and
!  fort.50 are diagnostic files. Fort.60 provides warning whenever the
!  estimated accuracy falls below a specified minimum, currently set
!  equal to 6. Writing to these files is controlled by logicals specified
!  in the module param. False suppresses the file; true enables it.
!  Debug controls fort.30 and fort.40, warn controls fort.60 and output
!  controls fort.20 and fort.30. The logical suffix controls whether the
!  accuracy estimates given in fort.20 are followed by a letter designating
!  how the accuracy was determined. 'w' indicates it is based on the
!  Wronskian and 'e' designates it is based on subtraction errors involved
!  in the calculations. Setting suffix = false suppresses the letter.
!  Information about these files as well as a discussion about accuracy,
!  expansion d coefficients and eigenvalues is given in the readme file.
!
        SW_COMPLEX, intent(in)   ::  c
        SW_REAL, intent (in)     ::  x, arg(narg)
        integer, intent (in)       ::  m, lnum, ioprad, iopang, iopnorm, narg
        SW_COMPLEX, intent (out) ::  r1c(lnum), r1dc(lnum), r2c(lnum), r2dc(lnum), &
                                       s1c(lnum, narg), s1dc(lnum, narg)
        SW_COMPLEX, intent (out) ::  eigout(lnum)
        integer, intent (out)      ::  ir1e(lnum), ir1de(lnum), ir2e(lnum), ir2de(lnum), &
                                       is1e(lnum, narg), is1de(lnum, narg), &
                                       naccr(lnum), naccs(lnum, narg), naccds(lnum, narg)

        SW_REAL ca, step1, step2, step3, xneu
!
!  open output files
if (output) then
#ifndef SWF_PRECISION_MPFR
        open(20, file='fort.20')
#endif
#ifndef SWF_PRECISION_MPFR
        open(30, file='fort.30')
#endif
end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
        open(40, file='fort.40')
#endif
#ifndef SWF_PRECISION_MPFR
        open(50, file='fort.50')
#endif
end if
if (warn) then
#ifndef SWF_PRECISION_MPFR
        open(60, file='fort.60')
#endif
end if
!
!  Here is where the user sets kindd, the number of bytes available
!  in double precision data for the computer that coblfcn is run on.
!  Similarly kindq, the number of bytes available in quadruple
!  precision data is set here. This allows coblfcn to be run on
!  computers with values for kindd and kindq different than 8 and 16,
!  respectively.
!
5       kindd = 8
        kindq = 16
!
!  Here the minimum desired accuray minacc is set to 8 decimal
!  digits for double precision arithmetic (knd = kindd).
!  The minimum desired accuracy for quadruple precision arithmetic
!  (knd = kindq) is set to 15 decimal digits when aimag(c) <= 20
!  and to 8 decimal digits when aimag(c) > 20. These can be changed
!  if desired. See the readme file.
!
#ifdef SWF_PRECISION_MPFR
    minacc = max(8, int(mpfr_bits * 0.3010299956639812d0) - 8)
#else
        if(knd == kindd) minacc = 8
        if(knd == kindq .and. aimag(c) <= SW_LITERAL(20.0e0_knd,"20.0e0")) minacc = 15
        if(knd == kindq .and. aimag(c) > SW_LITERAL(20.0e0_knd,"20.0e0")) minacc = 8
#endif
!
!     ndec: the maximum number of decimal digits available in real
!           arithmetic.
!     nex:  the maximum exponent available in real arithmetic.
!
        ca = abs(c)
        ndec = precision(ca)
        nex = range(ca) - 1
!
!  set array dimensions
        mnum = 1
        mmin = m
        minc = 0
        nbp = int(2 * (SW_CONVERT_REAL(c) + aimag(c)) / SW_LITERAL(3.1416,"3.1416"))
        maxe = max(50, nbp + 30) + 10
        maxe2 = maxe + maxe
        if(maxe2 < lnum) maxe2 = lnum
        maxm = mmin + minc * (mnum - 1)
        maxlp = lnum + maxm + 1
        maxint = 2 * (nbp + 33) + 306
        maxj = lnum + 3 * ndec + int(ca) + 5 + maxm
        maxp = max(lnum + 3 * ndec + int(ca) + 5, maxlp + 5)
        maxn = maxj
        maxpdr = 2 * int(ca) + 4 * ndec + int(100 * x) + 8
        neta = 30
        step1 = SW_LITERAL(0.1e0_knd,"0.1e0")
        step2 = SW_LITERAL(0.1e0_knd,"0.1e0")
        step3 = SW_LITERAL(0.8e0_knd,"0.8e0")
        nstep1 = 1
        nstep2 = 1
        nstep3 = 3
        ngau = 100 * (2 + int(ca / SW_LITERAL(500.0e0_knd,"500.0e0")))
        xneu = SW_LITERAL(0.3e0_knd,"0.3e0")
        if(ioprad /= 2) go to 10
          if(x < SW_LITERAL(0.2e0_knd,"0.2e0")) then
          step1 = x / SW_LITERAL(4.0e0_knd,"4.0e0")
          step2 = SW_LITERAL(0.075e0_knd,"0.075e0")
          step3 = SW_LITERAL(1.0e0_knd,"1.0e0") - step1 - step2
          nstep1 = 1
          nstep2 = 1
          nstep3 = 4
          ngau = 100 * (2 + int(ca / SW_LITERAL(500.0e0_knd,"500.0e0")))
          end if
!
          if(x < SW_LITERAL(0.1e0_knd,"0.1e0")) then
          step1 = x / SW_LITERAL(4.0e0_knd,"4.0e0")
          step2 = SW_LITERAL(0.025e0_knd,"0.025e0")
          step3 = SW_LITERAL(1.0e0_knd,"1.0e0") - step1 - step2
          nstep1 = 1
          nstep2 = 1
          nstep3 = 4
          ngau = 200
          if(ca > SW_LITERAL(500.0e0_knd,"500.0e0")) ngau = 200 * (2 + int(ca / SW_LITERAL(1000.0e0_knd,"1000.0e0")))
          end if
!
          if(x < SW_LITERAL(0.05e0_knd,"0.05e0")) then
          step1 = x / SW_LITERAL(15.0e0_knd,"15.0e0")
          step2 = SW_LITERAL(0.002e0_knd,"0.002e0")
          step3 = SW_LITERAL(1.0e0_knd,"1.0e0") - step1 - step2
          nstep1 = 1
          nstep2 = 1
          nstep3 = 2
          ngau = 300
          if(ca > SW_LITERAL(500.0e0_knd,"500.0e0")) ngau = 500
          if(ca > SW_LITERAL(1000.0e0_knd,"1000.0e0")) ngau = 800
          if(ca > SW_LITERAL(1500.0e0_knd,"1500.0e0")) ngau = 1000
          if(ca > SW_LITERAL(2000.0e0_knd,"2000.0e0")) ngau = 1200
          if(ca > SW_LITERAL(2500.0e0_knd,"2500.0e0")) ngau = 1500
          if(ca > SW_LITERAL(3000.0e0_knd,"3000.0e0")) ngau = 1700
          if(ca > SW_LITERAL(3500.0e0_knd,"3500.0e0")) ngau = 1900
          if(ca > SW_LITERAL(4000.0e0_knd,"4000.0e0")) ngau = 2200
          if(ca > SW_LITERAL(4500.0e0_knd,"4500.0e0")) ngau = 2500
          if(ca > SW_LITERAL(5000.0e0_knd,"5000.0e0")) ngau = 2500 + 300 * int((ca - &
      & SW_LITERAL(4500.0e0_knd,"4500.0e0"))/ &
             SW_LITERAL(500.0e0_knd,"500.0e0"))
          end if
!
          if(x < SW_LITERAL(0.01e0_knd,"0.01e0")) then
          step1 = x / SW_LITERAL(15.0e0_knd,"15.0e0")
          step2 = SW_LITERAL(0.002e0_knd,"0.002e0")
          step3 = SW_LITERAL(1.0e0_knd,"1.0e0") - step1 - step2
          nstep1 = 1
          nstep2 = 1
          nstep3 = 2
          ngau = 300
          if(ca > SW_LITERAL(500.0e0_knd,"500.0e0")) ngau = 600
          if(ca > SW_LITERAL(1000.0e0_knd,"1000.0e0")) ngau = 800
          if(ca > SW_LITERAL(1500.0e0_knd,"1500.0e0")) ngau = 1000
          if(ca > SW_LITERAL(2000.0e0_knd,"2000.0e0")) ngau = 300 * int(ca / SW_LITERAL(500.0e0_knd,"500.0e0"))
          end if
!
          if(x < SW_LITERAL(0.001e0_knd,"0.001e0")) then
          step1 = x / SW_LITERAL(15.0e0_knd,"15.0e0")
          step2 = SW_LITERAL(0.002e0_knd,"0.002e0")
          step3 = SW_LITERAL(1.0e0_knd,"1.0e0") - step1 - step2
          nstep1 = 3
          nstep2 = 1
          nstep3 = 2
          ngau = 600
          if(ca > SW_LITERAL(300.0e0_knd,"300.0e0")) ngau = 800
          if(ca > SW_LITERAL(1000.0e0_knd,"1000.0e0")) ngau = 900
          if(ca > SW_LITERAL(1500.0e0_knd,"1500.0e0")) ngau = 1000
          if(ca > SW_LITERAL(2000.0e0_knd,"2000.0e0")) ngau = 300 * int(ca / SW_LITERAL(500.0e0_knd,"500.0e0"))
            if(aimag(c) > SW_LITERAL(5.0e0_knd,"5.0e0")) then
            ngau = ngau + (ngau / 5) * min(5, int(aimag(c)) - 5)
            end if
          if(knd == kindq .and. x < SW_LITERAL(0.00001e0_knd,"0.00001e0")) ngau = 2 * ngau
          if(knd == kindq .and. x < SW_LITERAL(0.000001e0_knd,"0.000001e0")) ngau = 2 * ngau
          if(knd == kindd .and. aimag(c) > SW_LITERAL(4.0e0_knd,"4.0e0") .and. x < &
               SW_LITERAL(0.00001e0_knd,"0.00001e0")) ngau = 2 * ngau
          if(knd == kindd .and. aimag(c) > SW_LITERAL(4.0e0_knd,"4.0e0") .and. x < &
               SW_LITERAL(0.000001e0_knd,"0.000001e0")) ngau = 2 * ngau
          end if
!
        xneu = SW_LITERAL(0.3e0_knd,"0.3e0")
        if(ca > SW_LITERAL(100.0e0_knd,"100.0e0")) xneu = SW_LITERAL(0.04e0_knd,"0.04e0")
        if(ca > SW_LITERAL(600.0e0_knd,"600.0e0")) xneu = SW_LITERAL(0.03e0_knd,"0.03e0")
        if(ca > SW_LITERAL(800.0e0_knd,"800.0e0")) xneu = SW_LITERAL(0.01e0_knd,"0.01e0")
        if(aimag(c) > SW_LITERAL(50.0e0_knd,"50.0e0")) xneu = SW_LITERAL(0.01e0_knd,"0.01e0")
!
        if(x < SW_LITERAL(0.01e0_knd,"0.01e0")) go to 10
          if(knd == kindd) then
          if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) maxn = 2 * int(25 / (x * x) + 300 / x + 3 * ca+ &
                                     1250 * knd) + 5
          if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) maxn = 2 * int((lnum + ca / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                   200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x) + 5
          if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) maxn = 2 * int((lnum + ca / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                   300) / x) + 5
          if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) maxn = 2 * int(lnum + ca / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                   300) + 5
          end if
          if(knd == kindq) then
          if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) maxn = 2 * int(25 / (x * x) + 400 / x + 3 * ca+ &
                                     1250 * knd) + 5
          if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) maxn = 2 * int((lnum + ca / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                   350) * SW_LITERAL(1.4e0_knd,"1.4e0") / x) + 5
          if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) maxn = 2 * int((lnum + ca / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                   400) / x) + 5
          if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) maxn = 2 * int(lnum + ca / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                   400) + 5
          end if
        maxn = max(maxn + maxm, maxj)
10      maxp = max(maxn, maxp, maxpdr)
        maxq = lnum + 3 * ndec + int(ca) + maxm + maxm + 4
        if(knd == kindd .and. aimag(c) < SW_LITERAL(10.0e0_knd,"10.0e0") .and. SW_CONVERT_REAL(c) <= &
           SW_LITERAL(60.0e0_knd,"60.0e0") .and. SW_CONVERT_REAL(c) >= SW_LITERAL(10.0e0_knd,"10.0e0") .and. &
      & mmin <= 40 &
            .and. x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. x > SW_LITERAL(0.1e0_knd,"0.1e0")) &
               maxq = max(maxq, 250 - int(50 * x) + 4 + maxm + maxm)
        maxdr = maxpdr / 2 + 1
        maxd = maxn / 2 + 1
        maxmp = maxm + maxm + 5
        maxt = 1
        jnebmax = 30
        if(ioprad == 0) jnebmax = 1
        jnenmax = 10
        if(x < SW_LITERAL(0.05e0_knd,"0.05e0")) jnenmax = 1
        if(ioprad /= 2) jnenmax = 1
        if(iopang /= 0) maxt = narg
!
#ifdef SWF_PRECISION_MPFR
    ! Reject oversized work before main allocates its automatic arrays.
    if (.not.mpfr_workspace_ok(jnebmax,jnenmax,lnum,maxd,maxdr,maxe,maxe2,maxint,maxj,maxlp,maxmp, &
        maxn,maxp,maxpdr,maxq,maxt,narg,neta,ngau)) return
#endif
        call main (mmin, minc, mnum, lnum, c, ioprad, iopang, iopnorm, minacc, &
                   x, ngau, step1, nstep1, step2, nstep2, step3, nstep3, narg, &
                   arg, maxd, maxdr, maxe, maxe2, maxint, maxj, maxlp, maxm, &
                   maxmp, maxn, maxp, maxpdr, maxq, maxt, neta, jnenmax, &
                   jnebmax, xneu, ndec, nex, kindd, kindq, r1c, ir1e, r1dc, &
                   ir1de, r2c, ir2e, r2dc, ir2de, naccr, s1c, is1e, s1dc, is1de, naccs, naccds, eigout)
!
        end subroutine
!
!
        subroutine main (mmin, minc, mnum, lnum, cc, ioprad, iopang, iopnorm, &
                         minacc, x, ngau, step1, nstep1, step2, nstep2, step3, &
                         nstep3, narg, barg, maxd, maxdr, maxe, maxe2, maxint, &
                         maxj, maxlp, maxm, maxmp, maxn, maxp, maxpdr, &
                         maxq, maxt, neta, jnenmax, jnebmax, xneu, ndec, nex, &
                         kindd, kindq, r1c, ir1e, r1dc, ir1de, r2c, ir2e, r2dc, &
                         ir2de, nar, s1, is1, s1d, is1d, nas, nads, eig)
!
!  purpose:     To coordinate the calculation of both the oblate
!               spheroidal radial and angular functions and their
!               first derivatives using various algorithms.
!
!     input:    mmin   : minimum desired value of m
!               minc   : increment in m used to compute other values
!               mnum   : number of values of m that are desired
!               lnum   : desired number of values of l = m, m + 1, ...,
!                        m + lnum - 1
!               cc     : complex size parameter c
!               ioprad : equal to 0 if no radial functions are desired;
!                        equal to 1 if only radial functions of the
!                          first kind and their first derivatives are
!                          desired;
!                        equal to 2 if radial functions of both kinds
!                          and their first derivatives are desired
!               iopang : equal to 0 if no angular functions are desired;
!                        equal to 1 if only angular functions of the
!                          first kind are desired;
!                        equal to 2 if angular functions of the first
!                          kind and their first derivatives are desired
!               iopnorm: equal to 0 when the angular functions have
!                        the same norm as the corresponding associated
!                        Legendre functions;
!                        equal to 1 when the angular functions are
!                        scaled by the square root of the normalization
!                        of the corresponding Legendre function, giving
!                        them unity norm
!               minacc : desired minimum accuracy for the radial
!                        functions
!               x      : radial coordinate (shape parameter)
!               ngau   : order of the Gaussian quadrature to be used in
!                        computing integrals in subroutine pint for use
!                        in subroutine r2int where the integal method
!                        is used to calculate r2 and r2d
!               step1  : first step in eta for the Gaussian quadrature
!                        integration
!               nstep1 : number of equal substeps that step1 is divided
!                        into
!               step2  : second step in eta for the Gaussian quadrature
!                        integration
!               nstep2 : number of equal substeps that step2 is divided
!                        into
!               step3  : third and final step in eta for the Gaussian
!                        quadrature integration
!               nstep3 : number of equal substeps that step3 is divided
!                        into
!               ioparg : =0 if both arg1 and darg are angles in degrees
!                        =1 if arg1 and darg are dimensionless values
!                           of eta
!               narg   : number of desired eta values
!               barg   : vector of the narg eta values
!               maxd   : dimension of enr array containing ratios of
!                        the expansion d coefficients
!               maxdr  : dimension of drhor array containing special d
!                        coefficient ratios used in subroutine r2leg
!                        when computing the sum of Legendre functions of
!                        the first kind that appear in the Legendre
!                        function expansion for r2 and r2d
!               maxe   : dimension of both the vector of diagonal
!                        elements and the vector of subdiagonal elements
!                        used to obtain accurate estimates of the
!                        eigenvalues for both even and odd l - m
!               maxe2  : dimension of the vector containing all of the
!                        eigenvalue estimates, including both even and
!                        odd l - m (=2*maxe)
!               maxint : maximum number of terms available for computing
!                        r2 and r2d in the subroutine r2int; dimension
!                        of the arrays of integrals computed in
!                        subroutine pint
!               maxj   : equal to the dimension of the array of ratios
!                        of spherical Bessel functions of the first kind
!                        and the array of ratios of the first derivative
!                        of this Bessel function to the corresponding
!                        Bessel function
!               maxlp  : maximum value desired for l
!               maxm   : maximum value desired for m
!               maxmp  : maxm + 5; dimension of the integer array norme
!                        used in scaling of the Neumann functions in
!                        the integrands in subroutine pint
!               maxn   : dimension of the arrays of Neumann function
!                        ratios used in computing r2 and r2d
!               maxp   : dimension of arrays of Legendre functions of
!                        the first kind used in computing angular
!                        functions, in computing integrands in
!                        subroutine pint and in computing r2 and r2d in
!                        subroutine r2eta
!               maxpdr : dimension of the arrays of ratios of both
!                        Legendre functions of the first kind and their
!                        first derivatives used in the sum of these
!                        functions that contribute to r2 and r2d in
!                        subroutine r2leg
!               maxq   : dimension of arrays of ratios of Legendre
!                        functions of the second kind and ratios of
!                        their first derivatives used in their sum in
!                        subroutine r2leg
!               maxt   : equal to narg if angular functions are
!                        computed where it is the maximum value of the
!                        first index in the arrays of Legendre functions
!                        used in subroutine s1leg;
!                        otherwise equal to 1 to specify the
!                        first index for the Legendre functions used
!                        in the variable eta method for computing r2
!                        and r2d in subroutine r2eta
!               neta   : number of values available for eta in the
!                        variable eta method for calculating r2 and r2d
!                        (subroutine r2eta) and the variable eta method
!                        for calculating r1 and r1d (subroutine r1eta);
!                        set equal to 30
!               jnenmax: number of arrays of ratios of Legendre and
!                        Neumann functions stored as eta is varied in
!                        subroutine r2eta; when x >= 0.05, it is set
!                        equal to 10 so that the previous 10 sets of
!                        ratios are available to use without having to
!                        recalculate them when one of the previous
!                        values for eta is used again for a later value
!                        of l. If x < 0.05 so that r2eta will never be
!                        called, jnenmax is set equal to unity.
!               jnebmax: number of arrays of ratios of Legendre and
!                        Bessel functions stored as eta is varied in
!                        subroutine r1eta; set equal to the number of
!                        values of eta that are available. Thus the
!                        ratios never need to be recalculated when one
!                        of the previous values used for eta is used
!                        again for a later value of l
!               xneu   : minimum value of x for which either the
!                        Neumann expansion method r2neu0 or the variable
!                        eta method r2eta will be called
!               ndec   : number of decimal digits for real(knd)
!               nex    : maximum exponent for real(knd)
!               kindd  : kind value for double precision real data
!               kindq  : kind value for quadruple precision real data
!
!     output:   r1c    : array of lnum values for the characteristic
!                        of the radial function of the first kind
!               ir1e   : array of exponents corresponding to r1c
!               r1dc   : array of lnum values for the characteristic
!                        of the derivative of the radial function of
!                        the first kind)
!               ir1de  : array of exponents corresponding to r1dc
!               r2c    : array of lnum values for the characteristic
!                        of the radial function of the second kind
!               ir2e   : array of exponents corresponding to r2c
!               r2dc   : array of lnum values for the characteristic
!                        of the derivative of the radial function of
!                        the second kind
!               ir2de  : array of exponents corresponding to r2dc
!               nar    : integer vector of length lnum containing the
!                        estimated accuracy of the radial functions
!               s1     : two dimensional array of the characteristics
!                        of the angular functions of the first kind
!                        s1(i,j) is the characteristic for the jth
!                        value of eta and the degree = m + i -1
!                        (s1c in call to subroutine profcn)
!               is1    : array of exponents corresponding to s1 (is1e)
!               s1d    : two dimensional array of the characteristics
!                        of the first derivatives of the angular
!                        functions of the first kind; s1d(i,j) is the
!                        characteristic for the jth value of eta and
!                        the degree = m + i -1 (s1dc in call to
!                        subroutine profcn)
!               is1d   : array of exponents corresponding to s1d
!                       (is1de in call to subroutine profcn)
!               nas    : two-dimensional array nas(lnum,narg) containing
!                        narg estimated accuracy values for the angular functions
!                        for each of the lnum values of l
!               nads   : two-dimensional array nads(lnum,narg) containing
!                        narg estimated accuracy values for the first derivatives
!                        of the angular functions for each of the lnum values of l
!
    integer :: i, i2, ibflag1, ibflag2, icflag1, icoefn, icounter, idc01, idfe, idir
    integer :: idmfe, idmlfe, idmlmfe, idmlms1e, idmlmse, idmse, idneg, iegch, ieigflage, ieigflago
    integer :: ienre, ienro, ieta, ietacount, ifac1, ifac1d, ifac2, ifac2d, ifactor, iflag
    integer :: iflage, iflagep, iflageta, iflageta1, iflagint, iflagl1, iflagneu, iflago, iflagp, ifsub
    integer :: igau, iii, ijmax, im, imin, incnee, incnee1, incnflag, int5, int6
    integer :: intlim, iopang, iopbes, iopbesa, iopd, iopeige, iopeigo, iopeta, iopeta1, iopint
    integer :: iopleg, iopleg1, iopmatch, iopmatchp, iopnee, iopneu0, iopnorm, ioppsum, iopqnsum, ioprad
    integer :: ipcoefe, ipcoefe1, ipcoefet, ipcoefet1, ipcoefn, ipcoefo, ipcoefo1, ipdcoefe, ipdcoefe1, ipdcoefet
    integer :: ipdcoefet1, ipdcoefo, ipdcoefo1, ipint, iplflag, iqdm1, iqlegflag, iqm1, ir11e, ir1d1e
    integer :: ir1dee, ir1dein, ir1dem, ir1ee, ir1ein, ir1em, ir1ep, ir2dee, ir2die, ir2dl1e
    integer :: ir2dle, ir2dne, ir2ee, ir2ie, ir2l1e, ir2le, ir2ne, irtest, istarteta, istartint
    integer :: istartleg, istartneu0, isteta1, isub, isubd, iterm, itermpq, itest, itestm, itestme
    integer :: itestmo, ix, j, jacc, jang, jarg, jbes, jbes1, je, jelim
    integer :: jelim1, jeta, jeta1, jetaflag, jetam, jflageta1, jflagl, jflagleg, jint, jj
    integer :: jjflagl, jl, jleg, jleg1, jlegp, jlow1e, jlow1o, jlowe, jlowo, jn
    integer :: jnebmax, jnen, jnen1, jnencur, jnencur1, jnenlim, jnenlim1, jnenmax, jnet, jneu0
    integer :: jneu0max, jneu0s, jneu0x, jneu1, jneu1max, jneu1s, jnorm, jp, jsave, jsub
    integer :: jsub0, jsubf, jsubmf, jsubms, jsubtest, jtest, jtest0, jtest1, k, kflag
    integer :: kflagl, kindd, kindq, l, legflag, legstart, legstinc, leta, li, lim1max
    integer :: limax, limbesf, limcsav, limd, limdang, limdle, limdleg, limdlo, limdr, limdrad
    integer :: lime, lime2, limeig, limeta, limi, limint, limj, limjlim, limleg, limleg1
    integer :: limn, limneu0, limnlim, limnorm, limp, limpd, limpleg, limplim, limps1, limq
    integer :: limr1, lims1, lipl, liplopt, liplp, lips, listart, lneu0, lnum, m
    integer :: m2, mat, matest, matlim, max1e, max1o, maxd, maxdr, maxe, maxe2
    integer :: maxint, maxj, maxlp, maxm, maxmp, maxn, maxp, maxpdr, maxq, maxt
    integer :: mi, min1e, min1o, minacc, minc, mmin, mnum, naccc, nacccor, naccd
    integer :: nacceta, naccetab, naccetabp, naccetamax, naccetas, naccetasc, naccflag, naccint, naccintp, naccintw
    integer :: naccleg, naccleg1, naccleg1p, nacclegp, nacclegs, naccneu0, naccneu0p, naccneu0p2, naccneu0w, naccneu1
    integer :: naccnmax, naccr, naccr1, naccr1c, naccr1p, naccre, naccrep, naccrp, naccrpl, naccrplp
    integer :: naccrps, naccrs, naccrsav, naccrsavp, naccrt, naccrtp, nacetr1, nacetr1c, nacintsa, narg
    integer :: nbp, ndec, ndec1, nee, nee1, nee1count, nee1m, nee1st, neelow, neemax
    integer :: neta, netainp, netatry, nex, nfac, nflag, ngau, ngqs, nm1, nmatch
    integer :: norme, nsdneg, nsdrho, nsdrhor1, nstep1, nstep2, nstep3, nsub, nsub1, nsub1m
    integer :: nsub1mt, nsub1p, nsubd, nsubd1, nsubd1m, nsubd1p, nsubt
!
!  real(knd) and complex(knd) scalars
        SW_REAL aj1, aj2, apcoef, apcoefn, api, c, coefn, coefme, coefmo, dec, &
                  em, etaval, factor, factor1, pcoefn, pi, qdm0, qdm1, qm0, qm1, &
                  rm, rm2, step1, step2, step3, ten, termpq, teste, testeo, t1, &
                  t2, t3, t4, t5, t6, t7, wm, x, xb, xbninp, xl, xhigh, xlow, xneu
        SW_REAL ang, apcoef1, etaval1, pcoefe, pcoefet, pcoefo, pdcoefe, &
                  pdcoefo, pdcoefet, pcoefe1, pcoefet1, pcoefo1, pdcoefe1, &
                  pdcoefo1, pdcoefet1
        SW_REAL1 t11, t21, t31, t41, t51, t61, t71
!
        SW_COMPLEX cc, c2, c4, dfnorm, dmlf, dmfnorm, dmlmf, dmsnorm, dmlms, &
                     dmlms1, dneg, dc01, eigest, eigmat, eign, eigp, eigval, &
                     fac1, fac1d, fac2, fac2d, parg, r1cin, r1cm, r1dcin, r11c, &
                     r1dcm, r1d1c, r1ec, r1dec, r2ic, r2dic, r2lc, r2dlc, &
                     r2l1c, r2dl1c, r2nc, r2dnc, r2ec, r2dec, wronc, wronca, &
                     wroncb, wront
        SW_COMPLEX1 c21, c41
!
!  integer arrays with dimension lnum
        integer   ir1e(lnum), ir1de(lnum), ir2e(lnum), ir2de(lnum), &
                  match(lnum + 1), nar(lnum), iqdl(lnum), iql(lnum), ieigt(lnum), &
                  is1(lnum, narg), is1d(lnum, narg), nas(lnum, narg), nads(lnum, narg)
!
!  real(knd) arrays with dimension lnum
        SW_REAL qdl(lnum), ql(lnum)
!
!  complex(knd) arrays with dimension lnum
        SW_COMPLEX eig(lnum), r1c(lnum), r1dc(lnum), r2c(lnum), &
                     r2dc(lnum), s1(lnum, narg), s1d(lnum, narg)
!
!  integer and complex(knd) arrays with dimension lnum+1
        integer ifajo(lnum + 1)
        SW_COMPLEX fajo(lnum + 1)
!
!  complex(knd) arrays with dimension maxd
        SW_COMPLEX bliste(maxd), blisto(maxd), gliste(maxd), &
                     glisto(maxd), enr(maxd)
        SW_COMPLEX1 bliste1(maxd), blisto1(maxd), gliste1(maxd), &
                      glisto1(maxd)
!
!  complex(knd) arrays with dimension maxdr
        SW_COMPLEX drhor(maxdr)
!
!  complex(knd) arrays with dimension maxint
        SW_COMPLEX pint1(maxint), pint2(maxint), pint3(maxint), &
                     pint4(maxint), rpint1(maxint), rpint2(maxint)
!
!  complex(knd) array with dimension maxj
        SW_COMPLEX sbesf(maxj), sbesdf(maxj), sbesfe(maxj), sbesdfe(maxj)
        SW_COMPLEX, allocatable :: sbesfsv(:,:), sbesdfsv(:,:)
!
!  integer and real(knd) arrays with dimension maxlp
        integer ibese(maxlp), ipnormint(maxlp), ibesee(maxlp)
        integer, allocatable :: ibesesv(:,:)
        SW_REAL pnormint(maxlp)
!
!  complex(knd) arrays with dimension maxlp
        SW_COMPLEX sbesdr(maxlp), sbesn(maxlp), sneudr2(maxlp), sneudre(maxlp), sbesne(maxlp), &
          sbesdre(maxlp)
        SW_COMPLEX, allocatable :: sneudrsv(:,:), sbesnsv(:,:), sbesdrsv(:,:)
!
!  real(knd) array with dimension maxmp
        SW_REAL qdqr(maxmp)
!
!  complex(knc) array with dimension maxmp
        SW_COMPLEX enrneg(maxmp)
!
!  real(knd) arrays with dimension maxn
        SW_REAL prat1(maxn)
!
!  integer arrays with dimension maxn
        integer ineue2(maxn), ineuee(maxn)
        integer, allocatable :: ineuesv(:,:)
!
!  complex(knd) arrays with dimension maxn
        SW_COMPLEX sneufe(maxn), sneudfe(maxn), sneuf2(maxn), sneudf2(maxn), sneun2(maxn), sneune(maxn)
        SW_COMPLEX, allocatable :: sneufsv(:,:), sneudfsv(:,:), sneunsv(:,:)
!
!  real(knd) arrays with dimension given by maxp
        SW_REAL alpha(maxp), beta(maxp), coefa(maxp), coefb(maxp), coefc(maxp), coefd(maxp), coefe(maxp), &
          gamma(maxp), pdr(maxt, maxp), pdrat(maxt, maxp), pdratt(maxp), pr(maxt, maxp), prat(maxt, maxp), &
          pratb(maxp), pratt(maxp)
        SW_REAL, allocatable :: pratbsv(:,:), prattsv(:,:), pdrattsv(:,:)
!
!  real(knd) arrays with dimension given by maxp
        SW_REAL pratb1(maxp), pratt1(maxp), pdratt1(maxp)
        SW_REAL, allocatable :: pratbsv1(:,:), prattsv1(:,:), pdrattsv1(:,:)
!
!  real(knd) arrays with dimension maxpdr
        SW_REAL prx(maxpdr), pdrx(maxpdr)
!
!  real(knd) arrays with dimension maxq
        SW_REAL qrat(maxq), qdrat(maxq)
        SW_REAL qrat1(maxq), qdrat1(maxq)
!
!  real(knd) and integer arrays with dimension maxt
        SW_REAL barg(maxt), etainp(maxt), pdnorm(maxt), pdnorma(maxt), &
                  pnorm(maxt), pnorma(maxt), pdtempe(maxt), pdtempo(maxt), &
                  ptempe(maxt), ptempo(maxt), xin(maxt), xlninp(maxt)
        integer ipdnorm(maxt), ipdnorma(maxt), ipnorm(maxt), &
                ipnorma(maxt), ipdtempe(maxt), ipdtempo(maxt), &
                iptempe(maxt), iptempo(maxt), is1e(maxt), is1de(maxt), &
                naccs(maxt), naccds(maxt)
!
!  complex(knd) arrays with dimension maxt
        SW_COMPLEX s1c(maxt), s1dc(maxt)
!
!  real(knd) arrays with dimension ngau
        SW_REAL wr(ngau), xr(ngau)
!
!  complex(knd) arrays with dimension maxe2
        SW_COMPLEX eigt(maxe2)
!
!  complex(knd) arrays with dimension maxe
        SW_COMPLEX f(maxe), g(maxe)
        SW_COMPLEX d(maxe), e(maxe)
!
!  real(knd) arrays with dimension neta
        SW_REAL eta(neta), xbn(neta), xln(neta), wmeta2(neta)
!
!  miscellaneous integer arrays
        integer neeb(jnenmax), neeb1(jnebmax), limpsv(jnenmax), &
                limp1sv(jnebmax), limnsv(jnenmax), jelimsv(jnenmax), &
                jelim1sv(jnebmax), limjsv(jnebmax)
        character chr_w, chr_e
        if (suffix) then
            chr_e = 'e'
            chr_w = 'w'
        else
            chr_e = ' '
            chr_w = ' '
        end if
!
        c = abs(cc)
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** (nfac)
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        dec = ten ** (-ndec - 1)
        factor = ten ** (nex - 20)
        factor1 = SW_LITERAL(1.0e0_knd,"1.0e0") / factor
        ifactor = nex - 20
        jtest = ndec - minacc - 2
        pi = acos(-SW_LITERAL(1.0e0_knd,"1.0e0"))
        api = pi / SW_LITERAL(180.0e0_knd,"180.0e0")
        c2 = cc * cc
        c4 = c2 * c2
        c21 = c2
        c41 = c4

!
!  begin loops
          igau = 0
          ibflag1 = 1
          ibflag2 = 1
            if(knd == kindd) then
            nsubt = 2
            nsub1mt = 6
            end if
            if(knd == kindq) then
            nsubt = 4
            nsub1mt = 10
            end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
          if(knd == kindd .and. ioprad /= 0) write(40, 20) x, cc
#endif
#ifndef SWF_PRECISION_MPFR
20        format(1x,'x = ',e23.14,/,1x,'c = ',e23.14, e23.14)
#endif
#ifndef SWF_PRECISION_MPFR
          if(knd == kindq .and. ioprad /= 0) write(40, 25) x, cc
#endif
#ifndef SWF_PRECISION_MPFR
25        format(1x,'x = ',e39.30,/,1x,'c = ',e39.30, e39.30)
#endif
end if
          wront = SW_LITERAL(1.0e0_knd,"1.0e0") / (cc * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")))
            do 1540 mi = 1, mnum
            m = mmin + minc * (mi - 1)
            em = m
            m2 = m + m
if (debug) then
#ifndef SWF_PRECISION_MPFR
            if(knd == kindd .and. iopang /= 0) write(50, 30) cc, m
#endif
#ifndef SWF_PRECISION_MPFR
30          format(1x,'c = ',e23.14, e23.14,'; m = ',i5)
#endif
#ifndef SWF_PRECISION_MPFR
            if(knd == kindq .and. iopang /= 0) write(50, 35) cc, m
#endif
#ifndef SWF_PRECISION_MPFR
35          format(1x,'c = ',e39.30, e39.30,'; m = ',i5)
#endif
#ifndef SWF_PRECISION_MPFR
            if(ioprad /= 0) write(40, 40) m
#endif
#ifndef SWF_PRECISION_MPFR
40          format(1x,'m = ',i5)
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
            if(knd == kindd .and. iopang /= 0) write(30, 50) cc, m
#endif
#ifndef SWF_PRECISION_MPFR
50          format(1x,'c = ',e23.14, e23.14,'; m = ',i5)
#endif
#ifndef SWF_PRECISION_MPFR
            if(knd == kindq .and. iopang /= 0) write(30, 55) cc, m
#endif
#ifndef SWF_PRECISION_MPFR
55          format(1x,'c = ',e39.30, e39.30,'; m = ',i5)
#endif
end if
            rm = m
            rm2 = m + m
            icounter = 0
            limcsav = 0
            jbes = 3 * ndec + int(c)
            iopbes = 1
            iopeta1 = 0
            jflageta1 = 0
            iopint = 0
            iopleg = 0
            iopleg1 = 0
            iopneu0 = 0
            iopeta = 0
            if(ioprad /= 2) go to 60
              if(knd == kindd) then
              if(x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. c <= SW_LITERAL(20.0e0_knd,"20.0e0")) iopleg = 1
              if(x > SW_LITERAL(0.99e0_knd,"0.99e0") .and. c <= SW_LITERAL(20.0e0_knd,"20.0e0")) iopneu0 = 1
              end if
              if(knd == kindq) then
              if(x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. c <= SW_LITERAL(60.0e0_knd,"60.0e0")) iopleg = 1
              if(x > SW_LITERAL(0.99e0_knd,"0.99e0") .and. c <= SW_LITERAL(40.0e0_knd,"40.0e0")) iopneu0 = 1
              end if
60          continue
            jneu1max = 0
            jnen = 0
            incnee = 1
            if(x > SW_LITERAL(0.4e0_knd,"0.4e0")) incnee = 2
            iplflag = 0
            neelow = 28
            if(x > SW_LITERAL(0.1e0_knd,"0.1e0")) neelow = 26
            if(x > SW_LITERAL(0.2e0_knd,"0.2e0")) neelow = 24
            if(x > SW_LITERAL(0.3e0_knd,"0.3e0")) neelow = 22
            if(x > SW_LITERAL(0.4e0_knd,"0.4e0")) neelow = 20
            if(x > SW_LITERAL(0.5e0_knd,"0.5e0")) neelow = 18
            if(x > SW_LITERAL(0.6e0_knd,"0.6e0")) neelow = 14
            if(x > SW_LITERAL(0.7e0_knd,"0.7e0")) neelow = 12
            if(x > SW_LITERAL(0.8e0_knd,"0.8e0")) neelow = 8
            if(x > SW_LITERAL(0.9e0_knd,"0.9e0")) neelow = 2
            nee = neelow
            jnen1 = 0
            incnee1 = 1
            nee1 = 1
            idir = 0
            iflageta1 = 0
            nsub1p = ndec
            nsubd1p = ndec
            if(iopang == 0) go to 70
            limps1 = lnum + 3 * ndec + int(c)
            if((limps1 + 3) > maxp) limps1 = maxp - 3
            iopd = 0
            if(iopang == 2) iopd = 1
            call pleg_cached(m, limps1, maxp, limcsav, iopd, ndec, nex, barg, narg, &
                      maxt, pr, pdr, pdnorm, ipdnorm, pnorm, ipnorm, alpha, &
                      beta, gamma, coefa, coefb, coefc, coefd, coefe)
            limcsav = limps1
70          limj = lnum + 3 * ndec + int(c) + maxm
            if (x /= SW_LITERAL(0.0e0_knd,"0.0e0")) go to 170
!
!  calculation of factors for radial functions when x = 0
            fac1 = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"), SW_LITERAL(0.0e0_knd,"0.0e0"))
            ifac1 = 0
            if(m == 0) go to 100
              do 90 k = 1, m
              fac1 = fac1 * cc / (k + k + 1)
              if(abs(fac1) < factor) go to 80
              fac1 = fac1 / factor
              ifac1 = ifac1 + ifactor
              go to 90
80      if(abs(fac1) > factor1) go to 90
              fac1 = fac1 * factor
              ifac1 = ifac1 - ifactor
90            continue
100         iterm = int(log10(abs(fac1)))
            fac1 = fac1 * (ten ** (-iterm))
            ifac1 = ifac1 + iterm
            fac1d = fac1 * cc / (m + m + 3)
            ifac1d = ifac1
            if(ioprad == 1) go to 170
            fac2 = (m + m - 1) * pi / (SW_LITERAL(2.0e0_knd,"2.0e0") * cc)
            ifac2 = 0
            if(m == 0) go to 130
              do 120 k = 1, m
              fac2 = fac2 * cc / (k * SW_LITERAL(2.0e0_knd,"2.0e0"))
              if(abs(fac2) < factor) go to 110
              fac2 = fac2 / factor
              ifac2 = ifac2 + ifactor
              go to 120
110      if(abs(fac2) > factor1) go to 120
              fac2 = fac2 * factor
              ifac2 = ifac2 - ifactor
120           continue
130         iterm = int(log10(abs(fac2)))
            fac2 = fac2 * (ten ** (-iterm))
            ifac2 = ifac2 + iterm
            fac2d = (m + m - 1) * (m + m - 3) * (m + m + 1) * pi / (cc * cc * SW_LITERAL(2.0e0_knd,"2.0e0"))
            ifac2d = 0
            if(m == 0) go to 160
              do 150 k = 1, m
              fac2d = fac2d * cc / (k * SW_LITERAL(2.0e0_knd,"2.0e0"))
              if(abs(fac2d) < factor) go to 140
              fac2d = fac2d / factor
              ifac2d = ifac2d + ifactor
              go to 150
140      if(abs(fac2d) > factor1) go to 150
              fac2d = fac2d * factor
              ifac2d = ifac2d - ifactor
150         continue
160         iterm = int(log10(abs(fac2d)))
            fac2d = fac2d * (ten ** (-iterm))
            ifac2d = ifac2d + iterm
170         xb = sqrt(x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))
            if(ioprad == 0 .or. x == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 180
            prat1(1) = SW_LITERAL(1.0e0_knd,"1.0e0")
            prat1(2) = rm2 + SW_LITERAL(1.0e0_knd,"1.0e0")
              do jp = 3, limj
              aj1 = jp - 1
              aj2 = jp - 2
              prat1(jp) = (rm2 + aj1) * (rm2 + aj2) / (aj1 * aj2)
              end do
            pcoefn = (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) / (x * x)
            apcoefn = (rm / SW_LITERAL(2.0e0_knd,"2.0e0")) * log10(pcoefn)
            ipcoefn = int(apcoefn)
            pcoefn = ten ** (apcoefn - ipcoefn)
            if(mi /= 1) go to 180
            call sphbes(cc, x, limj, maxj, maxlp, nex, sbesf, sbesdf, sbesn, &
                        ibese, sbesdr)
180         continue
!
!  obtain starting eigenvalues eigt(i) for the Bouwkamp procedure
            nbp = int(2 * (SW_CONVERT_REAL(cc) + aimag(cc)) / SW_LITERAL(3.1416,"3.1416"))
            limeig = max(67, (4 * nbp) / 3)
            lime = max(50, nbp + 30)
            lime2 = lime + lime
              do 190 i = 1, lime
              xl = m + i + i - 2
              d(i) = xl * (xl + SW_LITERAL(1.0e0_knd,"1.0e0")) / c2 - (SW_LITERAL(2.0e0_knd,"2.0e0") * xl * (xl &
      & + SW_LITERAL(1.0e0_knd,"1.0e0"))- &
                   SW_LITERAL(2.0e0_knd,"2.0e0") * em * em - SW_LITERAL(1.0e0_knd,"1.0e0")) / &
      & ((SW_LITERAL(2.0e0_knd,"2.0e0") * xl- &
                   SW_LITERAL(1.0e0_knd,"1.0e0")) * (SW_LITERAL(2.0e0_knd,"2.0e0") * xl + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")))
190           continue
            nm1 = lime - 1
              do 200 i = 1, nm1
              xl = m + i + i - 2
              e(i) = (-SW_LITERAL(1.0e0_knd,"1.0e0") / (SW_LITERAL(2.0e0_knd,"2.0e0") * xl + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")))* &
                   sqrt(((xl + SW_LITERAL(2.0e0_knd,"2.0e0") + em) * (xl + SW_LITERAL(1.0e0_knd,"1.0e0") + em)* &
                   (xl + SW_LITERAL(2.0e0_knd,"2.0e0") - em) * (xl + (SW_LITERAL(1.0e0_knd,"1.0e0")) - em))/ &
                   ((SW_LITERAL(2.0e0_knd,"2.0e0") * xl + SW_LITERAL(5.0e0_knd,"5.0e0")) * &
      & (SW_LITERAL(2.0e0_knd,"2.0e0") * xl+ &
                   SW_LITERAL(1.0e0_knd,"1.0e0"))))
200           continue
            call cmtql1(lime, maxe, d, e, ndec)
              do 210 i = 1, lime
              f(i) = c2 * d(i)
210           continue
              do 220 i = 1, lime
              xl = m + i + i - 1
              d(i) = xl * (xl + SW_LITERAL(1.0e0_knd,"1.0e0")) / c2 - (SW_LITERAL(2.0e0_knd,"2.0e0") * xl * (xl &
      & + SW_LITERAL(1.0e0_knd,"1.0e0"))- &
                   SW_LITERAL(2.0e0_knd,"2.0e0") * em * em - SW_LITERAL(1.0e0_knd,"1.0e0")) / &
      & ((SW_LITERAL(2.0e0_knd,"2.0e0") * xl- &
                   SW_LITERAL(1.0e0_knd,"1.0e0")) * (SW_LITERAL(2.0e0_knd,"2.0e0") * xl + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")))
220           continue
            nm1 = lime - 1
              do 230 i = 1, nm1
              xl = m + i + i - 1
              e(i) = (-SW_LITERAL(1.0e0_knd,"1.0e0") / (SW_LITERAL(2.0e0_knd,"2.0e0") * xl + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")))* &
                   sqrt(((xl + SW_LITERAL(2.0e0_knd,"2.0e0") + em) * (xl + SW_LITERAL(1.0e0_knd,"1.0e0") + em)* &
                   (xl + SW_LITERAL(2.0e0_knd,"2.0e0") - em) * (xl + (SW_LITERAL(1.0e0_knd,"1.0e0")) - em))/ &
                   ((SW_LITERAL(2.0e0_knd,"2.0e0") * xl + SW_LITERAL(5.0e0_knd,"5.0e0")) * &
      & (SW_LITERAL(2.0e0_knd,"2.0e0") * xl+ &
                   SW_LITERAL(1.0e0_knd,"1.0e0"))))
230           continue
            call cmtql1(lime, maxe, d, e, ndec)
              do 240 i = 1, lime
              g(i) = c2 * d(i)
240           continue
            call eigorder(cc, lime, maxe, maxe2, f, g, m, lnum, limeig, eigt, &
                          lipl, liplp, lips)
!
!  determine the number of leading decimal digits of agreement
!  for lower order paired eigenvalues
            listart = 1
            matlim = min(lnum, nbp + 3)
            matlim = max(matlim, lipl + 1)
            if(matlim > lnum) matlim = lnum
            limi = 0
            ! Pair lookahead needs a zero sentinel beyond the requested degrees.
            match = 0
              do i = 2, matlim, 2
              match(i) = -int(log10(abs((eigt(i) - eigt(i - 1)) / eigt(i) &
                        +ten * dec)))
              if(match(i) < 0) match(i) = 0
              if(match(i) > 10) limi = i
              if(match(i) > ndec) match(i) = ndec
              if(match(i) > minacc + 1) listart = i + 1
              end do
              if(listart > 1) then
              iopleg = 0
              iopneu0 = 0
              end if
255         continue
              if(knd == kindd .and. c > SW_LITERAL(100.0e0_knd,"100.0e0")) then
               do i = 2, limi, 2
                  if(match(i) < 11) then
                  match(i) = 11
                  end if
                end do
              end if
!
!  prepare for do loop over index l
            iflag = 0
            iflagint = 0
            iflagneu = 0
            iqlegflag = 0
            ipint = 0
            intlim = maxint - 3
            istartint = 0
            xlow = SW_LITERAL(0.0005e0_knd,"0.0005e0")
            if(aimag(cc) > SW_LITERAL(2.0e0_knd,"2.0e0")) xlow = SW_LITERAL(0.0000001e0_knd,"0.0000001e0")
            if(x < xlow) istartint = 2
            xhigh = SW_LITERAL(0.2e0_knd,"0.2e0")
            if(x > xhigh) istartint = 2
            if(istartint == 2) iopint = 0
            if(ioprad == 2 .and. iopint == 0 .and. x <= SW_LITERAL(0.99e0_knd,"0.99e0")) iopleg = 1
            nflag = 0
            iflageta = 0
            ieta = 0
            naccr = minacc + 1
            naccrsav = minacc
            naccrsavp = minacc
            naccneu0p = 0
            naccneu0p2 = 0
            nacclegp = minacc
            naccintp = minacc
            naccrplp = 0
            naccetabp = 0
            legflag = 0
            jflagleg = 0
            legstart = m
            ioppsum = 1
            iopqnsum = 1
            jneu1 = 0
            jneu1s = 0
            jneu0 = 0
            jneu0s = 0
            icflag1 = 0
            nacintsa = 0
            jeta = 0
            jeta1 = 0
            jbes = 0
            jint = 0
            jlegp = 0
            jleg = 0
            jleg1 = 0
            jtest0 = 0
            jtest1 = 0
            naccetas = 0
            jetaflag = 0
            naccleg1p = 0
            ir1ep = 0
            istarteta = 1
            istartneu0 = 1
            istartleg = 1
            naccflag = 0
            jneu0x = 0
            limax = m
            isteta1 = 1
            iopeige = 0
            iopeigo = 0
            incnflag = 0
            ietacount = 0
            ieigflage = 1
            ieigflago = 1
            iopeige = 0
            iopeigo = 0
            iflagl1 = 0
            max1e = 0
            max1o = 0
            kflag = 0
              if(knd1 /= knd) then
              if(SW_CONVERT_REAL(cc) <= SW_LITERAL(10.0e0_knd,"10.0e0")) kflag = 2
              if(SW_CONVERT_REAL(cc) > SW_LITERAL(10.0e0_knd,"10.0e0") .and. SW_CONVERT_REAL(cc) <= &
      & SW_LITERAL(25.0e0_knd,"25.0e0") &
                  .and. aimag(cc) <= SW_LITERAL(15.0e0_knd,"15.0e0")) kflag = 2
              if(SW_CONVERT_REAL(cc) > SW_LITERAL(25.0e0_knd,"25.0e0") .and. SW_CONVERT_REAL(cc) <= &
      & SW_LITERAL(50.0e0_knd,"50.0e0") &
                  .and. aimag(cc) <= SW_LITERAL(10.0e0_knd,"10.0e0")) kflag = 2
              if(SW_CONVERT_REAL(cc) > SW_LITERAL(50.0e0_knd,"50.0e0") .and. SW_CONVERT_REAL(cc) <= &
      & SW_LITERAL(100.0e0_knd,"100.0e0") &
                  .and. aimag(cc) <= SW_LITERAL(9.0e0_knd,"9.0e0")) kflag = 2
              if(SW_CONVERT_REAL(cc) > SW_LITERAL(100.0e0_knd,"100.0e0") .and. SW_CONVERT_REAL(cc) <= &
      & SW_LITERAL(1000.0e0_knd,"1000.0e0") &
                  .and. aimag(cc) <= SW_LITERAL(7.0e0_knd,"7.0e0")) kflag = 2
              if(SW_CONVERT_REAL(cc) > SW_LITERAL(1000.0e0_knd,"1000.0e0") .and. SW_CONVERT_REAL(cc) <= &
      & SW_LITERAL(10000.0e0_knd,"10000.0e0") &
                  .and. aimag(cc) <= SW_LITERAL(6.0e0_knd,"6.0e0")) kflag = 2
              else
              kflag = 2
              end if
            if(knd == kindd .and. aimag(cc) < SW_LITERAL(10.0e0_knd,"10.0e0") .and. SW_CONVERT_REAL(cc) <= &
               SW_LITERAL(60.0e0_knd,"60.0e0") .and. SW_CONVERT_REAL(cc) >= SW_LITERAL(10.0e0_knd,"10.0e0") &
      & .and. m <= 40 &
                .and. x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. x > SW_LITERAL(0.1e0_knd,"0.1e0")) iflagl1 = 1
if (output) then
#ifndef SWF_PRECISION_MPFR
            if(knd == kindd .and. ioprad /= 0) write(20, 260) x, cc, m
#endif
#ifndef SWF_PRECISION_MPFR
260         format(1x, e23.14, e23.14, e23.14, i5)
#endif
#ifndef SWF_PRECISION_MPFR
            if(knd == kindq .and. ioprad /= 0) write(20, 265) x, cc, m
#endif
#ifndef SWF_PRECISION_MPFR
265         format(1x, e39.30, e39.30, e39.30, i5)
#endif
end if
              do 1510 li = 1, lnum
              l = m + (li - 1)
              nacccor = 0
              iopbesa = 0
if (output) then
#ifndef SWF_PRECISION_MPFR
              if(iopang /= 0) write(30, 270) l
#endif
#ifndef SWF_PRECISION_MPFR
270           format(1x, i6)
#endif
end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(iopang /= 0) write(50, 280) l
#endif
#ifndef SWF_PRECISION_MPFR
280           format(1x,'l = ',i6)
#endif
end if
              ix = l - m - 2 * ((l - m) / 2)
              if(ix == 0) naccflag = 0
              if(li == 1) naccrsav = minacc
              if(li == lips .or. li == liplp) legstart = l
              naccr = -1
              naccint = 0
              naccleg = 0
              naccneu0 = 0
              naccneu1 = 0
              naccleg1 = 0
              naccetab = 0
              naccrt = 0
              jflagl = 0
              neemax = 0
                if(lips /= lipl + 1 .and. li /= 1 .and. li == lips) then
                istartint = 0
                if(x < xlow) istartint = 2
                if(x > xhigh) istartint = 2
                iflag = 0
                iflagint = 0
                istartleg = 1
                istartneu0 = 1
                naccetas = 0
                jetaflag = 0
                iflageta = 0
                iflagneu = 0
                nee1 = 1
                isteta1 = 1
                iopeta = 0
                iopint = 0
                iopbes = 1
                iopeta1 = 0
                end if
              if(x < SW_LITERAL(0.05e0_knd,"0.05e0")) istarteta = 0
              if(ioprad == 2 .and. li == listart .and. iopneu0 == 0 .and. &
                 x >= xneu) iopneu0 = 1
              if(istartneu0 == 0) iopneu0 = 0
              if(istarteta == 0) iopeta = 0
              limdrad = 3 * ndec + int(c) + 10
              if(ioprad /= 0 .and. li /= 1) limdrad = jbes + jbes + 20+ &
                                          int(sqrt(c))
              if(ioprad == 2 .and. iopint /= 0 .and. li > listart .and. &
                  jint > jbes) limdrad = jint + jint + 20 + int(sqrt(c))
              limdang = 3 * ndec + int(c)
              if(iopang /= 0 .and. li /= 1) limdang = jang + jang + 20+ &
                                                  int(sqrt(c))
              if(iopang == 0) limd = limdrad
              if(ioprad == 0) limd = limdang
              if(iopang /= 0 .and. ioprad /= 0) limd = max(limdang, limdrad)
              if(li == 1) limnorm = limdrad
              if(li > 1) limnorm = jnorm + jnorm + 20 + int(sqrt(c))
              limd = max(limd, limnorm)
              if(ioprad /= 2) go to 290
              if(iopleg == 1) limdleg = l - m + 3 * ndec + int(c)
              if(iopleg == 2) limdleg = jleg + jleg + 20 + int(sqrt(c))
              if(iopleg /= 0 .and. li >= listart) limd = max(limd, limdleg)
                if(knd == kindd) then
                if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) lneu0 = 2 * int(25 / (x * x) + 300 / x + 3 * c+ &
                                          10000)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) lneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                         200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) lneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                         200) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) lneu0 = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                          200)
                end if
                if(knd == kindq) then
                if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) lneu0 = 2 * int(25 / (x * x) + 400 / x + 3 * c+ &
                                          14000)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) lneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                         350) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) lneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                         300) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) lneu0 = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                          300)
                end if
              if(iopneu0 == 3 .and. jtest0 > minacc .and. li /= listart + 1) &
                     lneu0 = jneu0max + jneu0max + 40 + int(sqrt(c)* &
                           (2 / min(SW_LITERAL(1.0e0_knd,"1.0e0"), x)) + 100 / x)
              if((iopneu0 /= 0 .and. li >= listart) .or. (x >= xneu &
                      .and. li == listart)) limd = max(limd, lneu0)
                if(knd == kindd) then
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) leta = 2 * int(25 / (x * x) + 300 / x + 3 * c+ &
                                         10000)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) leta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                         200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) leta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                        300) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) leta = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m + 300)
                end if
                if(knd == kindq) then
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) leta = 2 * int(25 / (x * x) + 400 / x + 3 * c+ &
                                         14000)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) leta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                         350)* &
                                        SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) leta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                        400) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) leta = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m + 400)
                end if
              if(iopeta == 3 .and. nacceta > minacc) &
                  leta = jeta + jeta + 40+ &
                       int(sqrt(c) * (2 / min(SW_LITERAL(1.0e0_knd,"1.0e0"), x)) + 5 / x)
              if((iopeta /= 0 .and. li >= listart) .or. (x >= SW_LITERAL(0.05e0_knd,"0.05e0") &
                      .and. li == listart)) limd = max(limd, leta)
290           continue
              if(ix == 0) limd = max(limd, max1e)
              if(ix == 0) limd = max(limd, max1o)
              if(limd > maxn) limd = maxn - 4
              if(2 * (limd / 2) /= limd) limd = limd - 1
              if(li <= limeig) eigmat = eigt(li)
              if(li > limeig) eigmat = SW_LITERAL(4.0e0_knd,"4.0e0") * eig(li - 1) - SW_LITERAL(6.0e0_knd,"6.0e0")* &
                            eig(li - 2) + SW_LITERAL(4.0e0_knd,"4.0e0") * eig(li - 3) - eig(li - 4)
              if(li <= 8) eigest = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              if(li > 8) eigest = SW_LITERAL(4.0e0_knd,"4.0e0") * eig(li - 2) - SW_LITERAL(6.0e0_knd,"6.0e0")* &
                            eig(li - 4) + SW_LITERAL(4.0e0_knd,"4.0e0") * eig(li - 6) - eig(li - 8)
!
!  use Bouwkamp procedure to obtain accurate eigenvalue
              ndec1 = precision(bliste1(1))
                if(li == 1) then
                jlowe = 1
                limdle = 2
                min1e = 2
                ienre = (3 * ndec + int(c)) / 2
                if(kflag /= 2) ienre = (3 * ndec1 + int(c)) / 2
                max1e = min(2 * ienre + 20, limd)
                jlow1e = 1
                end if
                if(li == 2) then
                jlowo = 1
                limdlo = 3
                min1o = 3
                ienro = (3 * ndec + int(c)) / 2
                if(kflag /= 2) ienro = (3 * ndec1 + int(c)) / 2
                max1o = min(2 * ienro + 20, limd)
                jlow1o = 1
                end if
                if(li > 2 .and. ix == 0) then
                max1e = min(limd, max1e)
                end if
                if(li > 2 .and. ix == 1) then
                max1o = min(limd, max1o)
                end if
!
!  compute the coeficients in the Bouwkamp method
              if(ix == 1) go to 310
!
!  beta coefficients (bliste) for l-m even
              if(limdle > limd) go to 300
              j = jlowe
                do i = limdle, limd, 2
                i2 = i + i
                t1 = i
                t2 = i - 1
                t3 = m2 + i
                t4 = m2 + i - 1
                t5 = m2 + i2 - 1
                t6 = m2 + i2 - 3
                t7 = m2 + i2 + 1
                bliste(j) = c4 * t1 * t2 * t3 * t4 / (t5 * t5 * t6 * t7)
                j = j + 1
                end do
                jsave = j
!
!  gamma coeficients (gliste) for l-m even
              j = jlowe
                do i = limdle - 1, limd + 1, 2
                i2 = i + i
                t1 = m + i - 1
                t2 = m + i
                t3 = m2 * m2 - 1
                t4 = m2 + i2 - 3
                t5 = m2 + i2 + 1
                gliste(j) = t1 * t2 - (SW_LITERAL(0.5e0_knd,"0.5e0")) * c2 * ((SW_LITERAL(1.0e0_knd,"1.0e0")) - t3/ &
                          (t4 * t5))
                j = j + 1
                end do
                limdle = limd + 2
                jlowe = jsave
300           continue
              go to 320
310           continue
!
!  beta coefficients (blisto) for l-m odd
              if(limdlo > limd) go to 320
              j = jlowo
                do i = limdlo, limd, 2
                i2 = i + i
                t1 = i
                t2 = i - 1
                t3 = m2 + i
                t4 = m2 + i - 1
                t5 = m2 + i2 - 1
                t6 = m2 + i2 - 3
                t7 = m2 + i2 + 1
                blisto(j) = c4 * t1 * t2 * t3 * t4 / (t5 * t5 * t6 * t7)
                j = j + 1
                end do
                jsave = j
!
!  gamma coeficient (glisto) for l-m odd
              j = jlowo
                do i = limdlo - 1, limd + 1, 2
                i2 = i + i
                t1 = m + i - 1
                t2 = m + i
                t3 = m2 * m2 - 1
                t4 = m2 + i2 - 3
                t5 = m2 + i2 + 1
                glisto(j) = t1 * t2 - (SW_LITERAL(0.5e0_knd,"0.5e0")) * c2 * ((SW_LITERAL(1.0e0_knd,"1.0e0")) - t3/ &
                          (t4 * t5))
                j = j + 1
                end do
                jlowo = jsave
                limdlo = limd + 1
320           continue
              if(kflag == 2) go to 350
              if(ix == 1) go to 340
!
!  beta coefficients (bliste1) for l-m even
              if(min1e > max1e) go to 330
              j = jlow1e
                do i = min1e, max1e, 2
                  if(knd1 /= knd) then
                  i2 = i + i
                  t11 = i
                  t21 = i - 1
                  t31 = m2 + i
                  t41 = m2 + i - 1
                  t51 = m2 + i2 - 1
                  t61 = m2 + i2 - 3
                  t71 = m2 + i2 + 1
                  bliste1(j) = c41 * t11 * t21 * t31 * t41 / (t51 * t51 * t61 * t71)
                  else
                  bliste1(j) = bliste(j)
                  end if
                j = j + 1
                end do
                jsave = j
!
!  gamma coeficients (gliste1) for l-m even
              j = jlow1e
              if(li > 2) j = jlow1e + 1
              imin = min1e - 1
              if(li > 2) imin = min1e + 1
                do i = imin, max1e + 1, 2
                  if(knd1 /= knd) then
                  i2 = i + i
                  t11 = m + i - 1
                  t21 = m + i
                  t31 = m2 * m2 - 1
                  t41 = m2 + i2 - 3
                  t51 = m2 + i2 + 1
                  gliste1(j) = t11 * t21 - (SW_LITERAL(0.5e0_knd1,"0.5e0")) * c21 * &
      & ((SW_LITERAL(1.0e0_knd1,"1.0e0")) - t31/ &
                             (t41 * t51))
                  else
                  gliste1(j) = gliste(j)
                  end if
                j = j + 1
                end do
                jlow1e = jsave
                min1e = max1e + 2
330           continue
              go to 350
340           continue
!
!  beta coefficients (blisto1) for l-m odd
              if(min1o > max1o) go to 350
              j = jlow1o
                do i = min1o, max1o, 2
                  if(knd1 /= knd) then
                  i2 = i + i
                  t11 = i
                  t21 = i - 1
                  t31 = m2 + i
                  t41 = m2 + i - 1
                  t51 = m2 + i2 - 1
                  t61 = m2 + i2 - 3
                  t71 = m2 + i2 + 1
                  blisto1(j) = c41 * t11 * t21 * t31 * t41 / (t51 * t51 * t61 * t71)
                  else
                  blisto1(j) = blisto(j)
                  end if
                j = j + 1
                end do
                jsave = j
!
!  gamma coeficient (glisto1) for l-m odd
              j = jlow1o
              if(li > 2) j = jlow1o + 1
              imin = min1o - 1
              if(li > 2) imin = min1o + 1
                do i = imin, max1o + 1, 2
                  if(knd1 /= knd) then
                  i2 = i + i
                  t11 = m + i - 1
                  t21 = m + i
                  t31 = m2 * m2 - 1
                  t41 = m2 + i2 - 3
                  t51 = m2 + i2 + 1
                  glisto1(j) = t11 * t21 - (SW_LITERAL(0.5e0_knd1,"0.5e0")) * c21 * &
      & ((SW_LITERAL(1.0e0_knd1,"1.0e0")) - t31/ &
                          (t41 * t51))
                  else
                  glisto1(j) = glisto(j)
                  end if
                j = j + 1
                end do
              min1o = max1o + 1
              jlow1o = jsave
350           continue
              itestm = ndec
              matest = 0
              eigp = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              eign = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              if(li > 2 .and. li <= lipl) eigp = eig(li - 2)
              if(li > 2 .and. li > lipl .and. li <= limeig) eigp = eig(li - 2)
                if(lips - 2 > 0 .and. li - 2 >= lips .and. li - 2 < liplp) then
                if(2 * ((lips - li + 2) / 2) /= lips - li + 2) eigp = eig(lips - 1)
                if(2 * ((lips - li + 2) / 2) == lips - li + 2) eigp = eig(lips - 2)
                end if
              if(li <= lipl) eign = eigt(li + 2)
              if(li > lipl .and. li <= limeig - 2) eign = eigt(li + 2)
                if(li + 2 >= lips .and. li + 2 < liplp) then
                if(2 * ((liplp - li - 2) / 2) /= liplp - li - 2) eign = eigt(liplp + 1)
                if(2 * ((liplp - li - 2) / 2) == liplp - li - 2) eign = eigt(liplp)
                end if
              if(li <= lipl) mat = match(li + 1 - ix)
              if(li > lipl) mat = 0
              matest = mat
                if(li <= lipl .and. li > 4) then
                nmatch = -int(log10(abs((eig(li - 1 - ix) - eig(li - 2 - ix))/ &
                        (eig(li - 1 - ix)) + ten * dec)))
                int5 = -int(log10(abs((eig(li - 1) - eigt(li - 1))/ &
                        (eig(li - 1)) + ten * dec)))
                int6 = -int(log10(abs((eig(li - 2) - eigt(li - 2))/ &
                        (eig(li - 1)) + ten * dec)))
                  if(nmatch > matest + 2) then
                  if(ix == 1 .and. int5 > int6 .and. iflage == 0) &
                      eigmat = eig(li - 1)
                  if(ix == 0 .and. int5 > int6 .and. iflago == 0) &
                      eigmat = eigt(li + 1)
                  matest = nmatch - 2
                  end if
                end if
              if(ix == 0 .and. li > 2) iflagep = iflage
              if(ix == 0) call conver (l, m, lnum, cc, limd, bliste, gliste, &
                                       bliste1, gliste1, ndec, ndec1, maxd, &
                                       ioprad, minacc, eigest, eigmat, lipl, &
                                       lips, liplp, mat, eigp, eign, kindd, &
                                       kindq, eigval, enr, ienre, itestme, &
                                       naccre, ieigt, iopeige, iflage, &
                                       kflag)
              if(ix == 1) call conver (l, m, lnum, cc, limd, blisto, glisto, &
                                       blisto1, glisto1, ndec, ndec1, maxd, &
                                       ioprad, minacc, eigest, eigmat, lipl, &
                                       lips, liplp, mat, eigp, eign, kindd, &
                                       kindq, eigval, enr, ienro, itestmo, &
                                       naccre, ieigt, iopeigo, iflago, &
                                       kflag)
              if(ix == 0) itestm = itestme
              if(ix == 1) itestm = itestmo
              eig(li) = eigval
              if(ix == 0) max1e = 2 * ienre + 20
              if(ix == 1) max1o = 2 * ienro + 20
380           call dnorm (l, m, cc, ndec, nex, limd, maxd, enr, ioprad, iopang, &
                          dc01, idc01, dfnorm, idfe, dmlf, idmlfe, dmfnorm, &
                          idmfe, dmlmf, idmlmfe, dmsnorm, idmse, dmlms, &
                          idmlmse, jnorm, jsubf, jsubmf, jsubms)
              jsub = max(jsubf, jsubmf)
              if(ioprad == 0) go to 1410
              if(li < listart) go to 385
              if(ioprad /= 2) go to 385
              if(li == listart .and. jsub <= ndec - naccrsav .and. x <= &
                  SW_LITERAL(0.99e0_knd,"0.99e0") .and. iopleg == 0 .and. iopleg1 == 0 .and. &
                  iopint == 1) iopleg = 1
              if(ndec - jsub > naccrsav - 2 .and. x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. &
              iopleg == 0 .and. iopleg1 == 0 .and. l >= legstart) iopleg = 1
                if(li == listart .and. x >= xneu) then
                  if(jsubf <= ndec - minacc) then
                  iopneu0 = 1
                  else
                  iopneu0 = 0
                  end if
                end if
              jsubtest = ndec - min(naccrsav, minacc)
              if(li /= listart .and. jsubf <= jsubtest .and. x >= xneu &
                 .and. iopneu0 == 0 .and. (iopleg == 0 .or. nacclegp < &
                minacc) .and. (iopint == 0 .or. naccintp < minacc) .and. &
                (iopleg1 == 0 .or. naccleg1p < minacc) .and. iopeta == 0) &
                     iopneu0 = 4
              if(istartneu0 == 0) iopneu0 = 0
              if((li == listart .or. iopeta /= 0) .and. iopneu0 == 4) &
                     iopneu0 = 1
              if(li == listart .and. iopneu0 == 1 .and. iopint == 1) &
                  iopint = 0
385           continue
              if(x /= SW_LITERAL(0.0e0_knd,"0.0e0")) go to 550
!
!  determine oblate radial functions of both kinds when x = 0
              ioppsum = 0
              limdr = int(c) + 2 * ndec
              nsdneg = 0
              if(ioprad == 2 .and. m /= 0) call dalt(l, m, cc, ndec, nex, &
                       limdr, maxdr, maxmp, ioppsum, eigval, enrneg, drhor, &
                       dneg, idneg, nsdneg, nsdrhor1, nsdrho)
              ifsub = max(jsub, nsdneg)
              if(m == 0) dneg = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              if(m == 0) idneg = 0
              naccr = min(ndec - ifsub - 1, naccre - 1, itestm - 1, ndec - 2)
              if(naccr < 0) naccr = 0
              naccr1 = min(ndec - jsubmf - 1, naccre - 1, itestm - 1, ndec - 2)
              if(ix == 1) go to 420
              if(li /= 1) fac1 = -SW_CONVERT_REAL(l - m, knd) * (l - m - 1) * fac1/ &
                                (SW_CONVERT_REAL(l + m, knd) * (l + m - 1))
              iterm = int(log10(abs(fac1)))
              fac1 = fac1 * (ten ** (-iterm))
              ifac1 = ifac1 + iterm
              r1c(li) = fac1 * dc01 / dmfnorm
              ir1e(li) = int(log10(abs(r1c(li))))
              r1c(li) = r1c(li) * (ten ** (-ir1e(li)))
              ir1e(li) = ir1e(li) + ifac1 + idc01 - idmfe
              if(abs(r1c(li)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 390
              r1c(li) = r1c(li) * ten
              ir1e(li) = ir1e(li) - 1
390           r1dc(li) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              ir1de(li) = 0
              if(ioprad == 1) go to 450
              r2dc(li) = SW_LITERAL(1.0e0_knd,"1.0e0") / (cc * r1c(li))
              ir2de(li) = int(log10(abs(r2dc(li))))
              r2dc(li) = r2dc(li) * (ten ** (-ir2de(li)))
              ir2de(li) = ir2de(li) - ir1e(li)
              if(abs(r2dc(li)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 400
              r2dc(li) = r2dc(li) * ten
              ir2de(li) = ir2de(li) - 1
400      if(naccr == 0) r2c(li) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              if(naccr == 0) ir2e(li) = 0
              if(li /= 1) fac2 = -SW_CONVERT_REAL(l + m - 1, knd) * (l - m - 1) * fac2/ &
                               (SW_CONVERT_REAL(l - m, knd) * (l + m))
              if(naccr == 0) go to 450
              r2c(li) = fac2 * dfnorm * dfnorm / (dneg * dc01 * dmfnorm)
              ir2e(li) = int(log10(abs(r2c(li))))
              r2c(li) = r2c(li) * (ten ** (-ir2e(li)))
              ir2e(li) = ir2e(li) + ifac2 - idneg - idc01 + idfe + idfe - idmfe
              if(abs(r2c(li)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 450
              r2c(li) = r2c(li) * ten
              ir2e(li) = ir2e(li) - 1
410           go to 450
420           r1c(li) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              ir1e(li) = 0
              if(li /= 2) fac1d = -(l - m) * (l - m - 1) * fac1d / ((l + m) * (l + m - 1))
              iterm = int(log10(abs(fac1d)))
              fac1d = fac1d * (ten ** (-iterm))
              ifac1d = ifac1d + iterm
              r1dc(li) = fac1d * dc01 / dmfnorm
              ir1de(li) = int(log10(abs(r1dc(li))))
              r1dc(li) = r1dc(li) * (ten ** (-ir1de(li)))
              ir1de(li) = ir1de(li) + ifac1d + idc01 - idmfe
              if(abs(r1dc(li)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 430
              r1dc(li) = r1dc(li) * ten
              ir1de(li) = ir1de(li) - 1
430      if(ioprad == 1) go to 450
!  The origin Wronskian contains the complex parameter, not its modulus.
              r2c(li) = -SW_LITERAL(1.0e0_knd,"1.0e0") / (cc * r1dc(li))
              ir2e(li) = int(log10(abs(r2c(li))))
              r2c(li) = r2c(li) * (ten ** (-ir2e(li)))
              ir2e(li) = ir2e(li) - ir1de(li)
              if(abs(r2c(li)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 440
              r2c(li) = r2c(li) * ten
              ir2e(li) = ir2e(li) - 1
440      if(naccr == 0) r2dc(li) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              if(naccr == 0) ir2de(li) = 0
              if(li /= 2) fac2d = -SW_CONVERT_REAL(l - m, knd) * (l + m) * fac2d/ &
                                (SW_CONVERT_REAL(l + m - 1, knd) * (l - m - 1))
              if(naccr == 0) go to 450
              r2dc(li) = fac2d * dfnorm * dfnorm / (dneg * dc01 * dmfnorm)
              ir2de(li) = int(log10(abs(r2dc(li))))
              r2dc(li) = r2dc(li) * (ten ** (-ir2de(li)))
              ir2de(li) = ir2de(li) + ifac2d - idneg - idc01 + idfe + idfe - idmfe
              if(abs(r2dc(li)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 450
              r2dc(li) = r2dc(li) * ten
              ir2de(li) = ir2de(li) - 1
450           continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
              write(40, 460)
#endif
#ifndef SWF_PRECISION_MPFR
460           format(5x,'calculated accurate values for r1 and r1d ', &
                     'using nonzero term in traditional Bessel ', &
                     'function expansion')
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 570) r1c(li), ir1e(li), r1dc(li), &
                                         ir1de(li)
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 575) r1c(li), ir1e(li), r1dc(li), &
                                         ir1de(li)
#endif
end if
              if(ioprad == 1) go to 1330
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(ix == 0) write(40, 500)
#endif
#ifndef SWF_PRECISION_MPFR
500           format(5x,'calculated r2 using nonzero term in Legendre', &
                    ' function expansion and r2d from Wronskian and r1')
#endif
#ifndef SWF_PRECISION_MPFR
              if(ix == 1) write(40, 510)
#endif
#ifndef SWF_PRECISION_MPFR
510           format(5x,'calculated r2d using nonzero term in ', &
                     'Legendre function expansion and r2 from ', &
                     'Wronskian and r1d')
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 520) r2c(li), ir2e(li), r2dc(li), &
                                         ir2de(li)
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 525) r2c(li), ir2e(li), r2dc(li), &
                                          ir2de(li)
#endif
#ifndef SWF_PRECISION_MPFR
520           format(10x,'r2 = ',f17.14, f17.14, i5, 5x,'r2d = ', &
                      f17.14, f17.14, i5)
#endif
#ifndef SWF_PRECISION_MPFR
525           format(10x,'r2 = ',f33.30, f33.30, i5,/,12x,'r2d = ', &
                      f33.30, f33.30, i5)
#endif
#ifndef SWF_PRECISION_MPFR
              if(ix == 0) write(40, 530) naccr, naccr1
#endif
#ifndef SWF_PRECISION_MPFR
530           format(12x,'r2 is accurate to ',I2,' decimal digits; r1,' &
                     ' r1d, and r2d are accurate to ',i2,' decimal' &
                     '  digits.')
#endif
#ifndef SWF_PRECISION_MPFR
              if(ix == 1) write(40, 540) naccr, naccr1
#endif
#ifndef SWF_PRECISION_MPFR
540           format(12x,'r2d is accurate to ',I2,' decimal digits. r1,' &
                     ' r1d, and r2 are accurate to ',i2,' decimal' &
                     '  digits.')
#endif
end if
              go to 1330
550           continue
!
!  determine oblate radial functions of the first kind
!    r1 calculation using traditional Bessel functions series (eta=1)
if (debug) then
#ifndef SWF_PRECISION_MPFR
              write(40, 560)
#endif
#ifndef SWF_PRECISION_MPFR
560           format(4x,'r1 and r1d calculation')
#endif
end if
              iopbesa = 0
              naccr1 = 0
                if(iopbes == 0) then
                jbes = jnorm
                go to 585
                end if
              if(li == 1) limr1 = 3 * ndec + int(c)
              if(li /= 1) limr1 = jbes + jbes + 20 + int(sqrt(c))
              limr1 = min(limr1, limj - m - 2)
              call r1bes(l, m, cc, x, limr1, ndec, maxd, enr, maxj, maxn, maxlp, &
                         nex, iflag, sbesf, sbesdf, sbesn, ibese, sbesdr, &
                         prat1, pcoefn, ipcoefn, dmfnorm, idmfe, ir1ep, r11c, &
                         ir11e, r1d1c, ir1d1e, jbes1, nsub, nsubd)
              jbes = jbes1
              iopbes = 2
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 570) r11c, ir11e, r1d1c, ir1d1e
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 575) r11c, ir11e, r1d1c, ir1d1e
#endif
#ifndef SWF_PRECISION_MPFR
570           format(10x,'r1 = ',f17.14, f17.14, i5, 5x,'r1d = ', &
                      f17.14, f17.14, i5)
#endif
#ifndef SWF_PRECISION_MPFR
575           format(10x,'r1 = ',f33.30, f33.30, i5,/,10x,'r1d = ', &
                      f33.30, f33.30, i5)
#endif
end if
              r1c(li) = r11c
              ir1e(li) = ir11e
              r1dc(li) = r1d1c
              ir1de(li) = ir1d1e
              iopbesa = 1
                if(l == m .and. (nsub > nsubt .or. nsubd > nsubt .or. &
                    jsubmf > nsubt)) then
                iopeta1 = 1
                iopbes = 0
                idir = 0
                nee1 = 1
                nsub1p = max(nsub, jsubmf)
                nsubd1p = max(nsubd, jsubmf)
                go to 580
                end if
                if(iopeta1 /= 0 .or. isteta1 /= 0) then
                  if(nsub <= nsubt .and. nsubd <= nsubt .and. jsubmf <= &
                     nsubt) then
                  iopeta1 = 0
                  if(li > 4 * nbp / 3) isteta1 = 0
                  else
                  iopbes = 0
                  iopeta1 = 2
                  idir = 0
                  nee1 = 1
                  iflageta1 = 0
                  nsub1p = max(nsub, jsubmf)
                  nsubd1p = max(nsubd, jsubmf)
                  end if
                go to 580
                end if
                if((li <= lipl + 1 .or. (li == lips .and. liplp /= lipl + 1) &
                  .or. (li == lips + 1 .and. liplp /= lipl + 1)) .and. l /= m &
                 .and. max(nsub, nsubd, jsubmf) > nsubt) then
                nee1 = 1
                idir = 0
                iflageta1 = 0
                jflageta1 = 0
                iopeta1 = 1
                iopbes = 0
                nsub1p = max(nsub, jsubmf)
                nsubd1p = max(nsubd, jsubmf)
                end if
580           continue
              naccr1 = ndec - 2 - max(nsub, nsubd, jsubmf)
              naccr1 = min(naccr1, naccre - 1, itestm - 1)
              naccr1c = min(naccre, itestm) - max(nsub, nsubd, jsubmf)
              if(naccr1 < 0) naccr1 = 0
585           continue
!
!    r1 calculation using the variable eta expansion
              if(iopeta1 == 0) go to 760
              if(.not.allocated(sbesfsv)) then
                allocate( sbesfsv(jnebmax, maxj), sbesdfsv(jnebmax, maxj), ibesesv(jnebmax, maxlp), &
                  sbesnsv(jnebmax, maxlp), sbesdrsv(jnebmax, maxlp), pratbsv1(jnebmax, maxp), &
                  prattsv1(jnebmax, maxp), pdrattsv1(jnebmax, maxp))
              end if
              liplopt = 0
              nee1st = nee1
              nee1count = 1
                if(li == lips .and. liplp /= lipl + 1 .and. li /= 1) then
                liplopt = 1
                idir = 0
                nsub1p = jsubmf
                nsubd1p = jsubmf
                nee1 = 1
                iflageta1 = 0
                jflageta1 = 0
                iopeta1 = 2
                end if
                if(ieta == 0) then
                  do jnet = 1, neta
                  ang = jnet * pi * SW_LITERAL(0.5e0_knd,"0.5e0") / (neta + 1)
                  eta(jnet) = cos(ang)
                  wmeta2(jnet) = SW_LITERAL(2.0e0_knd,"2.0e0") * (SW_LITERAL(1.0e0_knd,"1.0e0") + eta(jnet))* &
                               (sin(SW_LITERAL(0.5e0_knd,"0.5e0") * ang) ** 2)
                  xbn(jnet) = sqrt(x * x + wmeta2(jnet))
                  xln(jnet) = eta(jnet) * x / xbn(jnet)
                  end do
                ieta = 1
                end if
              if(iopeta1 == 1) iopeta1 = 2
590      if(iopeta1 == 3) go to 690
              etaval1 = eta(nee1)
600           xbninp = xbn(nee1)
              netainp = 1
              etainp(1) = eta(nee1)
              xlninp(1) = xln(nee1)
              limj = lnum + 3 * ndec + int(c) + m
              if(limj < maxlp + 1) limj = maxlp + 1
              if(limj > maxj) limj = maxj - 2
              limp = limj - m
              if(jnen1 == 0) go to 660
              jnenlim1 = jnen1
              if(jnen1 > jnebmax) jnenlim1 = jnebmax
              limplim = limp
              limjlim = limj
                do 650 jn = 1, jnenlim1
                if(nee1 /= neeb1(jn)) go to 650
                if(limplim > limp1sv(jn)) limplim = limp1sv(jn)
                if(limjlim > limjsv(jn)) limjlim = limjsv(jn)
                  do 610 je = 1, limplim
                  pratb1(je) = pratbsv1(jn, je)
                  pratt1(je) = prattsv1(jn, je)
                  pdratt1(je) = pdrattsv1(jn, je)
610               continue
                  do 620 je = 1, limjlim
                  sbesfe(je) = sbesfsv(jn, je)
                  sbesdfe(je) = sbesdfsv(jn, je)
620               continue
                  jelim = maxlp
                  if(maxlp > limj + 1) jelim = limj + 1
                  if(jelim1 > jelim1sv(jn)) jelim1 = jelim1sv(jn)
                  do 630 je = 1, jelim1
                  sbesne(je) = sbesnsv(jn, je)
                  sbesdre(je) = sbesdrsv(jn, je)
                  ibesee(je) = ibesesv(jn, je)
630               continue
                go to 680
650             continue
660           continue
              jnen1 = jnen1 + 1
              jnencur1 = jnen1 - (jnebmax * int((jnen1 - 1) / jnebmax))
              neeb1(jnencur1) = nee1
              call sphbes(cc, xbninp, limj, maxj, maxlp, nex, sbesfe, sbesdfe, &
                          sbesne, ibesee, sbesdre)
                do je = 1, limj
                sbesfsv(jnencur1, je) = sbesfe(je)
                sbesdfsv(jnencur1, je) = sbesdfe(je)
                limjsv(jnencur1) = limj
                end do
                jelim1 = maxlp
                if(maxlp > limj + 1) jelim1 = limj + 1
                  do 670 je = 1, jelim1
                  sbesnsv(jnencur1, je) = sbesne(je)
                  sbesdrsv(jnencur1, je) = sbesdre(je)
670               ibesesv(jnencur1, je) = ibesee(je)
                  jelim1sv(jnencur1) = jelim1
              iopd = 3
              call pleg_cached(m, limp, maxp, limcsav, iopd, ndec, nex, xlninp, &
                        netainp, maxt, prat, pdrat, pdnorma, ipdnorma, &
                        pnorma, ipnorma, alpha, beta, gamma, coefa, coefb, &
                        coefc, coefd, coefe)
              limcsav = max(limcsav, limp)
                do je = 1, limp
                pratt1(je) = prat(1, je)
                pdratt1(je) = pdrat(1, je)
                prattsv1(jnencur1, je) = pratt1(je)
                pdrattsv1(jnencur1, je) = pdratt1(je)
                limp1sv(jnencur1) = limp
                end do
              limpd = 2 * (lnum + int(c) + ndec)
              if(limpd > limp) limpd = limp
              iopd = 2
              call pleg_cached(m, limpd, maxp, limcsav, iopd, ndec, nex, etainp, &
                        netainp, maxt, prat, pdrat, pdnorma, ipdnorma, pnorma, &
                        ipnorma, alpha, beta, gamma, coefa, coefb, coefc, &
                        coefd, coefe)
                do je = 1, limpd
                pratb1(je) = prat(1, je)
                pratbsv1(jnencur1, je) = pratb1(je)
                end do
              pratb1(limpd + 1) = SW_LITERAL(0.0e0_knd,"0.0e0")
              pratb1(limpd + 2) = SW_LITERAL(0.0e0_knd,"0.0e0")
              pratbsv1(jnencur1, limpd + 1) = SW_LITERAL(0.0e0_knd,"0.0e0")
              pratbsv1(jnencur1, limpd + 2) = SW_LITERAL(0.0e0_knd,"0.0e0")
680           continue
              pcoefe1 = (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) / (xbn(nee1) * xbn(nee1))
              apcoef1 = (rm / SW_LITERAL(2.0e0_knd,"2.0e0")) * log10(pcoefe1)
              ipcoefe1 = int(apcoef1)
              pcoefe1 = ten ** (apcoef1 - ipcoefe1)
              pcoefo1 = pcoefe1 * pratt1(2) / pratb1(2)
              ipcoefo1 = ipcoefe1
              pdcoefe1 = pcoefe1
              if(m /= 0) pdcoefe1 = -pcoefe1 * rm * xln(nee1) * xbn(nee1)* &
                          xbn(nee1) / ((x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) * wmeta2(nee1))
              ipdcoefe1 = ipcoefe1
              pdcoefo1 = pdcoefe1 * pdratt1(2) / pratb1(2)
              ipdcoefo1 = ipdcoefe1
              if(li == 1) go to 690
                do jl = 3, li + ix, 2
                pcoefe1 = pcoefe1 * pratt1(jl) / pratb1(jl)
                iterm = log10(abs(pcoefe1))
                pcoefe1 = pcoefe1 * ten ** (-iterm)
                ipcoefe1 = ipcoefe1 + iterm
                pdcoefe1 = pdcoefe1 * pdratt1(jl) / pratb1(jl)
                iterm = log10(abs(pdcoefe1))
                pdcoefe1 = pdcoefe1 * ten ** (-iterm)
                ipdcoefe1 = ipdcoefe1 + iterm
                end do
              continue
              if(li < 3) go to 690
                do jl = 4, li + 1 - ix, 2
                pcoefo1 = pcoefo1 * pratt1(jl) / pratb1(jl)
                iterm = log10(abs(pcoefo1))
                pcoefo1 = pcoefo1 * ten ** (-iterm)
                ipcoefo1 = ipcoefo1 + iterm
                pdcoefo1 = pdcoefo1 * pdratt1(jl) / pratb1(jl)
                iterm = log10(abs(pdcoefo1))
                pdcoefo1 = pdcoefo1 * ten ** (-iterm)
                ipdcoefo1 = ipdcoefo1 + iterm
                end do
690      if(ix == 0) go to 700
              pcoefet1 = pcoefo1
              ipcoefet1 = ipcoefo1
              pcoefo1 = pcoefo1 * pratt1(li + 2) / pratb1(li + 2)
              iterm = int(log10(abs(pcoefo1)))
              pcoefo1 = pcoefo1 * ten ** (-iterm)
              ipcoefo1 = ipcoefo1 + iterm
              pdcoefet1 = pdcoefo1
              ipdcoefet1 = ipdcoefo1
              pdcoefo1 = pdcoefo1 * pdratt1(li + 2) / pratb1(li + 2)
              iterm = int(log10(abs(pdcoefo1)))
              pdcoefo1 = pdcoefo1 * ten ** (-iterm)
              ipdcoefo1 = ipdcoefo1 + iterm
              go to 710
700           pcoefet1 = pcoefe1
              ipcoefet1 = ipcoefe1
              pcoefe1 = pcoefe1 * pratt1(li + 2) / pratb1(li + 2)
              iterm = int(log10(abs(pcoefe1)))
              pcoefe1 = pcoefe1 * ten ** (-iterm)
              ipcoefe1 = ipcoefe1 + iterm
              pdcoefet1 = pdcoefe1
              ipdcoefet1 = ipdcoefe1
              pdcoefe1 = pdcoefe1 * pdratt1(li + 2) / pratb1(li + 2)
              iterm = int(log10(abs(pdcoefe1)))
              pdcoefe1 = pdcoefe1 * ten ** (-iterm)
              ipdcoefe1 = ipdcoefe1 + iterm
710           continue
              wm = wmeta2(nee1)
              limeta = l + 3 * ndec + int(c)
              if(iopeta1 == 3) limeta = jeta1 + jeta1 + 20
              if(limeta > limp - 2) limeta = limp - 2
              if(limeta > limd) limeta = limd
              limeta = min(limeta, maxj - m - 2)
              call r1eta(l, m, cc, x, etaval1, nee1, limeta, ndec, nex, maxd, &
                         maxlp, maxj, maxp, minacc, wm, enr, sbesfe, sbesne, &
                         ibesee, sbesdfe, sbesdre, pdratt1, pratb1, pratt1, &
                         pcoefet1, ipcoefet1, pdcoefet1, ipdcoefet1, ir1ep, &
                         r1ec, ir1ee, r1dec, ir1dee, nsub1, nsubd1, jeta1)
              if(iopbes == 0) jbes = jeta1
              if(iopbes /= 0) jbes = max(jbes, jeta1)
720           continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 730) etaval1, nee1, r1ec, ir1ee, &
                                             r1dec, ir1dee
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 735) etaval1, nee1, r1ec, ir1ee, &
                                           r1dec, ir1dee
#endif
#ifndef SWF_PRECISION_MPFR
730           format(15x,'eta = ',f17.14,'; nee = ',i4,/,10x,'r1 = ', &
                      f17.14, f17.14, i5, 5x,'r1d = ',f17.14, f17.14, i5)
#endif
#ifndef SWF_PRECISION_MPFR
735           format(15x,'eta = ',f17.14,'; nee = ',i4,/,10x,'r1 = ', &
                      f33.30, f33.30, i5,/,5x,'r1d = ',f33.30, f33.30, i5)
#endif
end if
                if(nsub1 <= nsubt .or. nsubd1 <= nsubt) then
                if(idir == 0) idir = -1
                iflageta1 = 0
                nsub1p = nsub1
                nsubd1p = nsubd1
                r1c(li) = r1ec
                ir1e(li) = ir1ee
                r1dc(li) = r1dec
                ir1de(li) = ir1dee
                  if(nee1 == 1 .and. nsub1 > jsubmf + 1 .and. nsubd1 > &
                     jsubmf + 1 .and. li > lipl .and. l > nbp) then
                  iopbes = 1
                  go to 750
                  end if
                if(jflageta1 /= 0) jflageta1 = jflageta1 - 1
                if(jflageta1 == 0) iopeta1 = 3
                go to 750
                end if
                if(idir == 0) then
                  if(nee1 == 1) then
                  r1cm = r1ec
                  ir1em = ir1ee
                  r1dcm = r1dec
                  ir1dem = ir1dee
                  nsub1m = nsub1
                  nsubd1m = nsubd1
                  nee1m = 1
                    if(iopbesa == 1 .and. nsub1 < nsub1p .and. nsubd1 < &
                    nsubd1p) then
                    r1c(li) = r1ec
                    ir1e(li) = ir1ee
                    r1dc(li) = r1dec
                    ir1de(li) = ir1dee
                    end if
                    if(iopbesa == 1 .and. nsub1 > nsub1p + 1 .and. nsubd1 > &
                    nsubd1p + 1 .and. li > 4 * nbp / 3) then
                    iopeta1 = 0
                    isteta1 = 0
                    iopbes = 2
                    go to 750
                    end if
                    if(iopbesa == 1 .and. nsub1 > nsub1p + 4 .and. nsubd1 > &
                    nsubd1p + 4) then
                    iopeta1 = 0
                    iopbes = 2
                    go to 750
                    end if
                  end if
                  if(nee1 /= 1 .and. ((nsub1 < nsub1m .and. nsubd1 <= &
                     nsubd1m) .or. (nsubd1 < nsubd1m .and. nsub1 <= &
                     nsub1m))) then
                  r1cm = r1ec
                  ir1em = ir1ee
                  r1dcm = r1dec
                  ir1dem = ir1dee
                  nsub1m = nsub1
                  nsubd1m = nsubd1
                  nee1m = nee1
                  end if
                  if(nee1 > neta - incnee1 .or. ((nsub1 > nsub1m + 1 .or. &
                    nsubd1 > nsubd1m + 1) .and. min(nsub1m, nsubd1m) < &
                    nsub1mt) .or. (nsub1 > nsub1m + 3 .and. nsubd1 > &
                    nsubd1m + 3)) then
                    r1c(li) = r1cm
                    ir1e(li) = ir1em
                    r1dc(li) = r1dcm
                    ir1de(li) = ir1dem
                    nsub1 = nsub1m
                    nsubd1 = nsubd1m
                    nsub1p = nsub1
                    nsubd1p = nsubd1
                    nee1 = nee1m
                    iopeta1 = 2
                    idir = -1
                    if(nee1 == 1) idir = 0
                    go to 750
                  end if
                  if(nee1 > nee1m + 3 .and. ((nsub1 <= nsub1m + 1 .and. &
                     nsubd1 <= nsubd1m + 1) .and. min(nsub1m, nsubd1m) &
                      < nsub1mt)) then
                    r1c(li) = r1cm
                    ir1e(li) = ir1em
                    r1dc(li) = r1dcm
                    ir1de(li) = ir1dem
                    nsub1 = nsub1m
                    nsubd1 = nsubd1m
                    nsub1p = nsub1
                    nsubd1p = nsubd1
                    nee1 = nee1m
                    iopeta1 = 2
                    idir = -1
                    go to 750
                  end if
                nee1 = nee1 + incnee1
                iopeta1 = 2
                nsub1p = nsub1
                nsubd1p = nsubd1
                go to 590
                end if
740       if((nsub1 > nsub1p .or. nsubd1 > nsubd1p) .and. &
                     iflageta1 == 1) &
                     then
                iflageta1 = 0
                nsub1 = nsub1p
                nsubd1 = nsubd1p
                iopeta1 = 2
                jflageta1 = 2
                nee1 = nee1 + incnee1 * (1 + nee1count)
                if(nee1 > neta) nee1 = neta
                go to 750
                end if
                if(max(nsub1, nsubd1) == max(nsub1p, nsubd1p) .and. nee1 /= &
                    nee1st) then
                nee1count = nee1count + 1
                else
                nee1count = 1
                end if
              r1c(li) = r1ec
              ir1e(li) = ir1ee
              r1dc(li) = r1dec
              ir1de(li) = ir1dee
              nsub1p = nsub1
              nsubd1p = nsubd1
              iflageta1 = 1
              nee1 = nee1 - incnee1
              iopeta1 = 2
                if(nee1 == 0 .and. nee1st == 1) then
                nee1 = 2
                idir = 0
                r1cm = r1ec
                ir1em = ir1ee
                r1dcm = r1dec
                ir1dem = ir1dee
                nsub1m = nsub1
                nsubd1m = nsubd1
                nee1m = 1
                iflageta1 = 0
                go to 590
                end if
                if(nee1 == 0 .and. nee1st /= 1) then
                  if(jsubmf <= min(nsub1p, nsubd1p)) then
                  iopbes = 1
                  iopeta1 = 2
                  else
                  nee1 = 1 + nee1count * incnee1
                  if(nee1 > neta) nee1 = neta
                  iopeta1 = 2
                  iflageta1 = 0
                  end if
                go to 750
                end if
              go to 590
750           continue
              nacetr1 = ndec - 2 - max(nsub1, nsubd1)
              nacetr1 = min(nacetr1, naccre - 1, itestm - 1)
              nacetr1c = min(naccre, itestm) - max(nsub1, nsubd1)
              if(nacetr1 < 0) nacetr1 = 0
                if(iopbesa == 1 .and. naccr1c >= nacetr1c) then
                iopbes = 1
                r1c(li) = r11c
                ir1e(li) = ir11e
                r1dc(li) = r1d1c
                ir1de(li) = ir1d1e
                else
                naccr1 = nacetr1
                naccr1c = nacetr1c
                end if
                if(nee1 == 1 .and. nsub1 > jsubmf + 1 .and. &
                   nsubd1 > jsubmf + 1 .and. li > lipl .and. l > nbp) then
                iopbes = 1
                end if
                if(nsub1p >= nsub1mt - 1 .and. nsubd1p >= nsub1mt - 1) then
                nee1 = 1
                idir = 0
                iflageta1 = 0
                jflageta1 = 0
                iopeta1 = 1
                end if
760           continue
              if(ioprad == 1) go to 1330
!
!  determine oblate radial functions of the second kind
!
if (debug) then
#ifndef SWF_PRECISION_MPFR
              write(40, 770)
#endif
#ifndef SWF_PRECISION_MPFR
770           format(4x,'r2 and r2d calculation')
#endif
end if
!
!  decide whether to use values of r1 and r1d for r2 and r2d
              naccrpl = ir1e(li) + ir1de(li) + int(log10(abs(r1c(li)* &
                      r1dc(li)) * c * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))))
              if(naccrpl < 0) naccrpl = 0
              if(naccrpl > ndec) naccrpl = ndec
              if(min(naccrpl, naccr1) > 0) then
                naccr = min(naccrpl, naccr1)
                r2c(li) = SW_CONVERT_COMPLEX(-aimag(r1c(li)), SW_CONVERT_REAL(r1c(li)), knd)
                ir2e(li) = ir1e(li)
                r2dc(li) = SW_CONVERT_COMPLEX(-aimag(r1dc(li)), SW_CONVERT_REAL(r1dc(li)), knd)
                ir2de(li) = ir1de(li)
                end if
              naccrt = 0
              iopmatch = 1
              nmatch = 0
              iii = -int(log10(x) - SW_LITERAL(0.699e0_knd,"0.699e0"))
              if(iii < 0) iii = 0
                if(li <= lipl .and. match(2) /= 0) then
                  if(ix == 0) then
                  nmatch = -int(log10(abs((eig(li) - eigt(li + 1))/ &
                                    (eig(li)) + ten * dec)))
                  if(nmatch > ndec) nmatch = ndec
                  if(min(nmatch - 2, naccr1) >= minacc .and. li >= listart) &
                     listart = li + 2
                  end if
                  if(ix == 1) then
                  nmatch = -int(log10(abs((eig(li) - eig(li - 1))/ &
                                    (eig(li)) + ten * dec)))
                  if(nmatch > ndec) nmatch = ndec
                  if(min(nmatch - 3, naccr1) >= minacc .and. li >= &
                       listart - 1) listart = li + 3
                  end if
                  if(li >= listart .or. (knd == kindq .and. match(li + 1 - ix) &
                     -iii < minacc) .or. (knd == kindd .and. match(li + 1 - ix) &
                     -iii < 4)) then
                    if(min(naccrpl, naccr1) >= minacc) then
                    iopint = 0
                    iopleg = 0
                    iopleg1 = 0
                    iopneu0 = 0
                    iopeta = 0
                    naccr = min(naccrpl, naccr1)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                    write(40, 775) l, naccr
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
                    write(20, 1350) l, r1c(li), ir1e(li), r1dc(li), &
                                   ir1de(li), r2c(li), ir2e(li), r2dc(li), &
                                   ir2de(li), naccr, chr_e
#endif
end if
                    go to 1400
                    end if
                    if(ix == 0) then
                    naccrt = min(match(li + 1) - 2, naccr1)
                    naccr = naccrt
                      if(min(naccrpl, naccr1) >= max(naccrt, 2)) then
                      naccr = min(naccrpl, naccr1)
                      iopmatch = 0
if (debug) then
#ifndef SWF_PRECISION_MPFR
                      if(naccr > 0) write(40, 775) l, naccr
#endif
#ifndef SWF_PRECISION_MPFR
775                   format(8x,'values for r2 and r2dc for l = ',i6, &
                             ' accurate to ',i2,' digits are given by' &
                             ' ir1 and ir1d')
#endif
end if
                      end if
                    end if
                    if(ix == 1) then
                    wroncb = r1c(li) * r1dc(li - 1) * ten ** (ir1e(li)+ &
                           ir1de(li - 1))
                    wronca = r1c(li - 1) * r1dc(li)* &
                           ten ** (ir1e(li - 1) + ir1de(li))
                    wronc = wronca - wroncb
                    naccrt = -int(log10(abs((wronc - wront) / wront) + dec))
                    if(naccrt > ndec) naccrt = ndec
                    if(naccrt < 0) naccrt = 0
                    nacccor = -int(log10(abs((wronca - wroncb) / wronca)+ &
                            dec))
                    if(nacccor < 0) nacccor = 0
                    naccrt = naccrt + nacccor
                    if(naccrt > ndec) naccrt = ndec
                    naccrt = min(naccrt, nmatch, naccr1)
                    naccr = naccrt
                      if(min(naccrpl, naccr1) >= max(naccrt, 1)) then
                      naccr = min(naccrpl, naccr1)
                      iopmatch = 0
if (debug) then
#ifndef SWF_PRECISION_MPFR
                      write(40, 775) l, naccr
#endif
end if
                      end if
                    end if
                  end if
                  if(li < listart .and. ((knd == kindq .and. &
                     match(li + 1 - ix) - iii >= minacc) .or. (knd == kindd &
                      .and. match(li + 1 - ix) - iii >= 4))) then
                    if(ix == 0) then
                    naccrt = min(match(li + 1) - 2, naccr1)
                    if(naccrt < 0) naccrt = 0
                    naccr = naccrt
                    end if
                  go to 1390
                  end if
                if(x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. iopleg == 0 .and. l >= legstart &
                    .and. ndec - jsub >= naccr) iopleg = 1
                if(x < SW_LITERAL(0.01e0_knd,"0.01e0") .and. iopleg == 0 .and. l >= legstart &
                    .and. ndec - jsub >= match(li + 1 - ix) - iii) iopleg = 1
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0") .and. x <= SW_LITERAL(0.9e0_knd,"0.9e0") .and. jsub > &
                   ndec - minacc .and. iopleg == 0 .and. iopeta == 0) iopeta = 4
                if(li == listart .and. iopeta == 4) iopeta = 1
                if(x > SW_LITERAL(0.99e0_knd,"0.99e0") .and. iopneu0 == 0 .and. jsubf < &
                   ndec - naccr) iopneu0 = 4
                if(li == listart .and. iopneu0 == 4) iopneu0 = 1
                if(x <= xhigh .and. x >= xlow .and. iopint == 0 .and. &
                    iopmatch == 1 .and. match(li + 1 - ix) - iii < minacc &
                         .and. iopleg == 0) iopint = 1
                if(nacclegp > minacc) iopint = 0
                end if
                if(li > lipl .and. min(naccrpl, naccr1) > 1) then
                naccr = min(naccrpl, naccr1)
                iopmatch = 0
if (debug) then
#ifndef SWF_PRECISION_MPFR
                if(naccr > 0) write(40, 775) l, naccr
#endif
end if
                  if(naccr >= minacc) then
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1350) l, r1c(li), ir1e(li), r1dc(li), &
                                 ir1de(li), r2c(li), ir2e(li), r2dc(li), &
                                 ir2de(li), naccr, chr_e
#endif
end if
                  iopint = 0
                  iopleg = 0
                  iopleg1 = 0
                  if(min(naccrpl, naccr1) > minacc + 2) iopneu0 = 0
                  iopeta = 0
                  go to 1400
                  end if
                end if
                if(li > lipl .or. match(2) == 0) then
                if(x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. iopleg == 0 .and. l >= legstart &
                    .and. ndec - jsub > min(minacc, naccrsav - 2)) iopleg = 1
                if(x > SW_LITERAL(0.99e0_knd,"0.99e0") .and. ndec - jsubf >= naccrsav .and. &
                   iopneu0 == 0 .and. istartneu0 == 1) iopneu0 = 4
                if(iopeta /= 0 .and. iopneu0 == 4) iopneu0 = 1
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0") .and. iopint == 0 .and. iopleg == 0 .and. &
                    iopeta == 0 .and. iopneu0 == 0) iopeta = 4
                if(x <= xhigh .and. x >= xlow .and. iopint == 0) iopint = 1
                if(nacclegp > minacc) iopint = 0
                end if
              r1cin = r1c(li)
              ir1ein = ir1e(li)
              r1dcin = r1dc(li)
              ir1dein = ir1de(li)
780           continue
!
!     r2 calculation using integration technique
              if(iopint == 0 .or. istartint == 2) go to 830
                if(li > intlim - 5) then
                istartint = 2
                iopint = 0
                go to 830
                end if
              if(iopint > 1) go to 800
              limint = maxint - 4
              if(igau == 1) go to 790
              call gauss_cached(ngau, ndec, xr, wr)
              igau = 1
790      if(iopint == 1 .and. ipint == 1) iopint = 2
              if(ipint == 1) go to 800
              ngqs = nstep1 + nstep2 + nstep3
              parg = cc * sqrt(x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))
              lim1max = 4 * int(abs(SW_CONVERT_REAL(parg)) + abs(aimag(parg))) + 25
              call pint(cc, m, lnum, x, limint, maxint, maxlp, maxmp, lim1max, &
                        ndec, nex, ngqs, ngau, wr, xr, step1, nstep1, step2, &
                        nstep2, step3, nstep3, intlim, rpint1, rpint2, pint1, &
                        pint2, pint3, pint4, norme, pnormint, ipnormint, &
                        coefme, coefmo)
              iopint = 2
800           continue
              if(iopint == 2) limint = maxint - 6
              if(iopint == 3) limint = jint + jint + 20 + int(sqrt(c))
              if(limint > intlim) limint = intlim - 1
              if(2 * (limint / 2) /= limint) limint = limint - 1
              call r2int(l, m, cc, x, limint, ndec, nex, maxd, enr, dc01, idc01, &
                         maxint, maxmp, maxlp, intlim, rpint1, rpint2, &
                         pint1, pint2, pint3, pint4, norme, pnormint, &
                         ipnormint, coefme, coefmo, ipint, r2ic, ir2ie, &
                         r2dic, ir2die, jint, coefn, icoefn, isub, isubd)
              if(ipint == 0) ipint = 1
              naccrs = naccr
              wronca = r1c(li) * r2dic * ten ** (ir1e(li) + ir2die)
              wroncb = r2ic * r1dc(li) * ten ** (ir2ie + ir1de(li))
              wronc = wronca - wroncb
              naccint = -int(log10(abs((wronc - wront) / wront) + dec)- &
                         SW_LITERAL(0.5e0_knd,"0.5e0"))
              if(naccint < 0) naccint = 0
              if(naccint > ndec - 1) naccint = ndec - 1
              nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
              if(nacccor < 0) nacccor = 0
              if(nacccor > naccrpl) nacccor = naccrpl
              if(nacccor > 0) naccint = min(naccint + nacccor, naccr1)
              if(x > SW_LITERAL(0.1e0_knd,"0.1e0")) go to 805
              naccintw = naccint
              jacc = 0
              if((wronca * wroncb) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
                    jacc = int(log10(abs(wronca / wroncb)))
              if(jacc > 0) naccint = min(naccint, ndec - isub - 1)
              if(jacc < 0) naccint = min(naccint, ndec - isubd - 1)
              if(jacc == 0) naccint = min(naccint, ndec - max(isub, isubd) - 1)
              naccc = 0
                if(jacc > 0 .and. (ir2ie - ir1e(li)) < nex - 10) then
                naccc = int(log10(abs(r2ic / (r1c(li)* &
                       (SW_LITERAL(10.0e0_knd,"10.0e0") ** (ir1e(li) - ir2ie))+ &
                       SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * &
      & r2ic))) - SW_LITERAL(0.5e0_knd,"0.5e0"))
                if(naccc > 0) naccc = 0
                end if
                if(jacc < 0 .and. (ir2die - ir1de(li)) < nex - 10) then
                naccc = int(log10(abs(r2dic / (r1dc(li)* &
                       (SW_LITERAL(10.0e0_knd,"10.0e0") ** (ir1de(li) - ir2die))+ &
                       SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * &
      & r2dic))) - SW_LITERAL(0.5e0_knd,"0.5e0"))
                if(naccc > 0) naccc = 0
                end if
              naccint = min(naccintw, naccint - naccc)
              iopint = 3
              if(naccint < 0) naccint = 0
805           continue
                if(naccint > naccr .or. (naccint == naccr .and. naccr &
                    == naccrt .and. x < SW_LITERAL(0.1e0_knd,"0.1e0"))) then
                naccr = naccint
                jflagl = 0
                r2c(li) = r2ic
                ir2e(li) = ir2ie
                r2dc(li) = r2dic
                ir2de(li) = ir2die
                iopmatch = 0
                end if
810           continue
                if(naccint >= minacc) iflagint = 1
                if(naccint > minacc + 1 .and. naccintp > minacc + 1) then
                iopleg1 = 0
                iopleg = 0
                iopneu0 = 0
                iopeta = 0
                end if
                if(naccint <= minacc) then
                if(x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. ndec - jsub > min(naccint, &
                   naccrs, naccrsav - 2) .and. l >= legstart .and. iopleg == 0) &
                   iopleg = 1
                if(x >= xneu) iflagneu = 1
                if(iflagneu == 1 .and. (ndec - jsubf) >= minacc .and. &
                   iopneu0 == 0 .and. iopeta == 0 .and. istartneu0 == 1) &
                     iopneu0 = 4
                if(iopneu0 == 4 .and. (l == listart .or. iopeta /= 0)) &
                     iopneu0 = 1
                if(iflagneu == 1 .and. iopneu0 == 0 .and. iopeta == 0 &
                    .and. iflageta == 0 .and. x >= SW_LITERAL(0.05e0_knd,"0.05e0")) iopeta = 4
                if(iopeta == 4 .and. l == listart) iopeta = 1
                end if
              naccintp = naccint
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 820) naccint, r2ic, ir2ie, r2dic, &
                                             ir2die
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 825) naccint, r2ic, ir2ie, r2dic, &
                                             ir2die
#endif
#ifndef SWF_PRECISION_MPFR
820           format(15x,'accuracy in decimal digits = ',i2,/,10x, &
                     'r2 = ',f17.14, f17.14, i5, 5x,'r2d = ', &
                     f17.14, f17.14, i5)
#endif
#ifndef SWF_PRECISION_MPFR
825           format(15x,'accuracy in decimal digits = ',i2,/,10x, &
                     'r2 = ',f33.30, f33.30, i5,/10x,'r2d = ',f33.30, &
                     f33.30, i5)
#endif
end if
                if(istartint == 1) then
                istartint = 0
                if(naccint == 0 .and. li > max(nbp, liplp)) istartint = 2
                go to 1320
                end if
830           continue
!
!     r2 calculation using a Legendre expansion and joining factor
              if(l < legstart) iopleg = 0
              if(ndec - jsub < 3) iopleg = 0
              if(ndec - jsub < max(naccr, nmatch - iii)) &
                   iopleg = 0
                if(iopleg == 0 .or. (naccr >= minacc .and. naccr == naccint) &
                    .or. (naccr == naccrt .and. nmatch - 2 >= minacc .and. &
                   x >= SW_LITERAL(0.01e0_knd,"0.01e0"))) then
                if(iopleg == 2) iopleg = 1
                go to 940
                end if
              if(jflagleg == 1) go to 900
              jflagleg = 1
              limdr = c + 2 * ndec + 50 * x + 2
              if(limdr > maxdr) limdr = maxdr
              if(ioppsum == 0) go to 840
              xin(1) = x
              limpleg = limdr + limdr
              if(limpleg > maxp - 2) limpleg = maxp - 2
              iopd = 4
              call pleg_cached(m, limpleg, maxp, limcsav, iopd, ndec, nex, xin, 1, maxt, &
                        prat, pdrat, pdnorma, ipdnorma, pnorma, ipnorma, &
                        alpha, beta, gamma, coefa, coefb, coefc, coefd, coefe)
              limcsav = max(limcsav, limpleg)
                do jj = 1, limpleg
                prx(jj) = prat(1, jj)
                pdrx(jj) = pdrat(1, jj)
                end do
840       if(iqlegflag == 0) then
                limq = lnum + 3 * ndec + int(c) + 2
                if(knd == kindd .and. aimag(cc) < SW_LITERAL(10.0e0_knd,"10.0e0") .and. &
                   SW_CONVERT_REAL(cc) <= SW_LITERAL(60.0e0_knd,"60.0e0") .and. SW_CONVERT_REAL(cc) >= &
      & SW_LITERAL(10.0e0_knd,"10.0e0") &
                    .and. m <= 40 .and. x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. x > SW_LITERAL(0.1e0_knd,"0.1e0")) &
                  limq = max(limq, 250 - int(50 * x) + 2)
                         call qleg(m, lnum, limq, maxmp, maxq, x, ndec, nex, iflagl1, &
                     qdrat, qdqr, qdm1, iqdm1, qdl, iqdl, qrat, qm1, iqm1, ql, &
                     iql, termpq, itermpq, qrat1, qdrat1, qm0, qdm0)
                iqlegflag = 1
                end if
              fajo(1) = cc / (rm2 - SW_LITERAL(1.0e0_knd,"1.0e0"))
              ifajo(1) = 0
              if(m == 0) go to 870
                do im = 1, m
                fajo(1) = fajo(1) * (im + im) / cc
                if(abs(fajo(1)) < SW_LITERAL(1.0e+10_knd,"1.0e+10")) go to 850
                fajo(1) = fajo(1) * (SW_LITERAL(1.0e-10_knd,"1.0e-10"))
                ifajo(1) = ifajo(1) + 10
850             continue
                if(abs(fajo(1)) > SW_LITERAL(1.0e-10_knd,"1.0e-10")) go to 860
                fajo(1) = fajo(1) * (SW_LITERAL(1.0e+10_knd,"1.0e+10"))
                ifajo(1) = ifajo(1) - 10
860             continue
                end do
870           continue
              if(lnum == 1) go to 900
              fajo(2) = -cc * fajo(1) / (rm2 - SW_LITERAL(3.0e0_knd,"3.0e0"))
              ifajo(2) = ifajo(1)
              if(lnum == 2) go to 900
                do jl = 3, lnum - 1, 2
                fajo(jl) = fajo(jl - 2) * (jl + m + m - 1) / (jl - 2)
                ifajo(jl) = ifajo(jl - 2)
                  if(abs(fajo(jl)) > SW_LITERAL(1.0e10_knd,"1.0e10")) then
                  fajo(jl) = fajo(jl) * SW_LITERAL(1.0e-10_knd,"1.0e-10")
                  ifajo(jl) = ifajo(jl) + 10
                  end if
                fajo(jl + 1) = fajo(jl - 1) * (jl + m + m - 1) / (jl)
                ifajo(jl + 1) = ifajo(jl - 1)
                  if(abs(fajo(jl + 1)) > SW_LITERAL(1.0e10_knd,"1.0e10")) then
                  fajo(jl + 1) = fajo(jl + 1) * SW_LITERAL(1.0e-10_knd,"1.0e-10")
                  ifajo(jl + 1) = ifajo(jl + 1) + 10
                  end if
                end do
                if(2 * (lnum / 2) /= lnum .and. lnum >= 3) then
                fajo(lnum) = fajo(lnum - 2) * (lnum + m + m - 1) / (lnum - 2)
                ifajo(lnum) = ifajo(lnum - 2)
                end if
900           continue
              limleg = l - m + 3 * ndec + int(c)
              limdr = int(c) + 2 * ndec + int(50 * x)
              if(iopleg == 2) limleg = jleg + jleg + 20 + int(sqrt(c))
              if(iopleg == 2) limdr = jlegp + 10 + int(sqrt(c) / 2)
              if(limdr > maxdr - 4) limdr = maxdr - 4
              if(limleg > limq - 4) limleg = limq - 4
              nsdrhor1 = 0
              nsdneg = 0
              nsdrho = 0
              call dalt(l, m, cc, ndec, nex, limdr, maxdr, maxmp, ioppsum, &
                        eigval, enrneg, drhor, dneg, idneg, nsdneg, nsdrhor1, &
                        nsdrho)
              kflagl = 0
              ifsub = max(jsub, nsdneg)
              call r2leg(l, m, cc, x, lnum, minacc, limleg, limdr, iflagp, ndec, &
                         nex, maxd, maxmp, maxpdr, maxdr, maxq, enr, enrneg, &
                         drhor, nsdrhor1, nsdrho, dc01, idc01, dneg, idneg, &
                         nsdneg, dfnorm, idfe, dmfnorm, idmfe, prx, pdrx, &
                         qdrat, qdqr, qdm1, iqdm1, qdl, iqdl, qrat, qm1, iqm1, &
                         ql, iql, fajo, ifajo, ifsub, jsub, termpq, itermpq, &
                         ioppsum, iopqnsum, r1cin, ir1ein, r1dcin, ir1dein, &
                         naccr1, naccrpl, itestm, r2lc, ir2le, r2dlc, ir2dle, &
                         jleg, jlegp, jflagl, naccleg, kflagl, isub, isubd, &
                         nacccor)
              iopleg = 2
                if(naccleg > naccr .or. (naccleg == naccr .and. x &
                    < SW_LITERAL(0.1e0_knd,"0.1e0"))) then
                naccr = naccleg
                r2c(li) = r2lc
                ir2e(li) = ir2le
                r2dc(li) = r2dlc
                ir2de(li) = ir2dle
                iopmatch = 0
                end if
910           continue
              nacclegs = naccleg
              if(kflagl == 1) nacclegs = 0
                if(naccleg > minacc + 1 .and. nacclegp &
                   > minacc + 1 .and. li > max(liplp + 10, nbp)) then
                istartint = 2
                iopint = 0
                end if
                if(naccleg < minacc) then
                if(knd == kindd .and. aimag(cc) < SW_LITERAL(10.0e0_knd,"10.0e0") .and. &
                   SW_CONVERT_REAL(cc) <= SW_LITERAL(60.0e0_knd,"60.0e0") .and. SW_CONVERT_REAL(cc) >= &
      & SW_LITERAL(10.0e0_knd,"10.0e0") &
                    .and. m <= 40 .and. x <= SW_LITERAL(0.99e0_knd,"0.99e0") .and. x > SW_LITERAL(0.1e0_knd,"0.1e0") &
                    .and. li < nbp .and. naccr < minacc) iopleg1 = 1
                if(iopleg1 == 0 .and. x >= xneu .and. iopneu0 == 0 .and. &
                   istartneu0 == 1 .and. iopeta == 0 .and. ndec - jsubf > &
                   naccr) iopneu0 = 4
                if(iopneu0 == 4 .and. (li == listart .or. iopeta /= 0)) &
                     iopneu0 = 1
                end if
                if(naccleg < naccrsav - 2 .and. naccleg < naccrsavp - 2 .and. &
                   naccleg < minacc .and. li > 2) then
                if(iopint /= 0 .and. naccint > naccleg + 2 .and. &
                   naccint > nacclegp + 2 .and. istartleg == 1) iopleg = 0
                if(iopint == 0) itest = naccrsav
                if(iopint /= 0) itest = min(naccint, naccrsav)
                  if(iopleg1 == 0 .and. istartleg == 1) then
                  legstinc = min(naccrsav, naccrsavp, minacc)- &
                     max(naccleg, nacclegp)
                  if(legstinc < 4) legstinc = 1
                  legstart = l + legstinc
                  if(abs(aimag(cc)) >= SW_LITERAL(5.0e0_knd,"5.0e0") .and. ((ir1e(li)+ &
                     ir1de(li)) > 2 .or. li < nbp)) legstart = l + 1
                  if(legstart < l + 1) legstart = l + 1
                  if(legstart == l + 1 .and. iopleg == 0) iopleg = 1
                  end if
                if(iopleg1 /= 0 .and. istartleg == 1) legstart= &
                   l + minacc - nacclegs
                end if
                if(naccleg >= minacc .and. nacclegp >= minacc) then
                iopleg1 = 0
                iopneu0 = 0
                iopeta = 0
                irtest = max(ir1e(li), ir1de(li))
                  if(li > max(nbp, liplp) .and. irtest < -10) then
                  iopint = 0
                  istartleg = 0
                  istartneu0 = 0
                  end if
                end if
                if(naccleg == minacc .and. nacclegp < minacc) then
                  if(iopneu0 /= 0 .and. istartneu0 == 1) &
                     then
                  iopneu0 = 4
                  if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) iopeta = 4
                  end if
                end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
920      if(knd == kindd) write(40, 820) naccleg, r2lc, ir2le, r2dlc, &
                                             ir2dle
#else
920 continue
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 825) naccleg, r2lc, ir2le, r2dlc, &
                                             ir2dle
#endif
end if
              nacclegp = naccleg
              if(naccleg <= 0) iopleg = 0
940           continue
!
!     r2 calculation using the Baber and Hasse Legendre expansion
              if(iopleg1 == 0) go to 960
                if(iqlegflag == 0) then
                limq = max(lnum + 3 * ndec + int(c) + 2, 250 - int(50 * x) + 2)
                call qleg(m, lnum, limq, maxmp, maxq, x, ndec, nex, iflagl1, &
                          qdrat, qdqr, qdm1, iqdm1, qdl, iqdl, qrat, qm1, iqm1, &
                          ql, iql, termpq, itermpq, qrat1, qdrat1, qm0, qdm0)
                iqlegflag = 1
                end if
              if(iopleg1 == 1) limleg1 = 250 - int(50 * x)
              if(iopleg1 /= 1) limleg1 = jleg1 + 20
              if(limleg1 > 250 - int(50 * x)) limleg1 = 250- &
                                         int(50 * x)
              call r2leg1(l, m, cc, x, limleg1, maxq, ndec, eigval, qrat1, &
                          qdrat1, qm0, qdm0, r1cin, ir1ein, r2l1c, ir2l1e, &
                          r2dl1c, ir2dl1e, jleg1)
              wronca = r1c(li) * r2dl1c * ten ** (ir1e(li) + ir2dl1e)
              wroncb = r2l1c * r1dc(li) * ten ** (ir2l1e + ir1de(li))
              wronc = wronca - wroncb
              naccleg1 = -int(log10(abs((wronc - wront) / wront) + dec))
              if(naccleg1 < 0) naccleg1 = 0
              if(naccleg1 > ndec) naccleg1 = ndec
                if(naccleg1 > 0) then
                nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
                if(nacccor < 0) nacccor = 0
                if(nacccor > naccrpl) nacccor = naccrpl
                naccleg1 = min(naccleg1 + nacccor, naccr1)
                end if
              if(iopleg == 2 .and. naccleg >= naccleg1) iopleg1 = 0
                if(naccleg1 < minacc + 1 .and. iopleg == 0) then
                iopleg = 1
                end if
              if(naccleg1 >= minacc .and. iopneu0 /= 0 .and. iopeta == 0) &
                  iopneu0 = 4
                naccleg1p = naccleg1
                if(naccleg1 > naccr) then
                r2c(li) = r2l1c
                ir2e(li) = ir2l1e
                r2dc(li) = r2dl1c
                ir2de(li) = ir2dl1e
                naccr = naccleg1
                iopleg1 = 2
                iopmatch = 0
                end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 820) naccleg1, r2l1c, ir2l1e, &
                                             r2dl1c, ir2dl1e
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 825) naccleg1, r2l1c, ir2l1e, &
                                             r2dl1c, ir2dl1e
#endif
end if
960           continue
!
!     r2 calculation using Neumann function expansion with eta set
!     equal to 0
              if(iopneu0 == 0 .or. istartneu0 == 0 .or. ndec - jsubf <= naccr &
                  .or. (naccr >= minacc .and. naccr /= naccrt .and. x < &
                 SW_LITERAL(0.1e0_knd,"0.1e0"))) go to 1080
              if(iopneu0 > 1) go to 1050
              if(ibflag2 == 0) go to 1040
                if(knd == kindd) then
                if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) limn = 2 * int(25 / (x * x) + 300 / x+ &
                                         3 * c + 10000) + 2
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limn = 2 * int((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0")* &
                                         maxm + 200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x) + 2
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limn = 2 * int((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0")* &
                                         maxm + 200) / x) + 2
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limn = 2 * int(lnum + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                        200) + 2
                end if
                if(knd == kindq) then
                if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) limn = 2 * int(25 / (x * x) + 400 / x+ &
                                         3 * c + 14000) + 2
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limn = 2 * int((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0")* &
                                         maxm + 350) * SW_LITERAL(1.4e0_knd,"1.4e0") / x) + 2
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limn = 2 * int((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0")* &
                                         maxm + 300) / x) + 2
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limn = 2 * int(lnum + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * maxm+ &
                                        300) + 2
                end if
              limn = limn + maxm
              if(limn > maxn) limn = maxn - 2
              limbesf = 4 * int(SW_CONVERT_REAL(cc * xb) + abs(aimag(cc * xb))) + 25
              call sphneu(cc, xb, limn, maxn, maxlp, limbesf, ndec, nex, &
                          sneuf2, sneun2, ineue2, sneudf2, sneudr2)
              ibflag2 = 0
1040          continue
              iopneu0 = iopneu0 + 1
1050          continue
              if(iopneu0 == 4) go to 1080
                if(knd == kindd) then
                if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) limneu0 = 2 * int(25 / (x * x) + 300 / x + 3 * c+ &
                                           10000)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           200) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limneu0 = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           200)
                end if
                if(knd == kindq) then
                if(x >= SW_LITERAL(0.01e0_knd,"0.01e0")) limneu0 = 2 * int(25 / (x * x) + 400 / x + 3 * c+ &
                                            14000)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           350) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limneu0 = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           300) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limneu0 = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           300)
                end if
              if(iopneu0 == 3 .and. jtest0 >= minacc) &
                  limneu0 = jneu0max + jneu0max + 40+ &
                          int(sqrt(c) * (2 / min(SW_LITERAL(1.0e0_knd,"1.0e0"), x)) + 100 / x)
              if(limneu0 > limd - 2) limneu0 = limd - 2
              limneu0 = min(limneu0, limn - m - 2)
              iopneu0 = 3
              call r2neu0(l, m, cc, x, limneu0, ndec, nex, maxd, maxlp, maxn, &
                          minacc, enr, sneuf2, sneun2, ineue2, sneudf2, &
                          sneudr2, dfnorm, idfe, r1dcin, ir1dein, r2nc, ir2ne, &
                          r2dnc, ir2dne, jneu0, jtest0, jsub0)
              jneu0max = max(jneu0s, jneu0)
              jneu0s = jneu0
              naccrs = naccr
              wronca = r1c(li) * r2dnc * ten ** (ir1e(li) + ir2dne)
              wroncb = r2nc * r1dc(li) * ten ** (ir2ne + ir1de(li))
              wronc = wronca - wroncb
              naccneu0 = -int(log10(abs((wronc - wront) / wront) + dec))
              if(naccneu0 < 0) naccneu0 = 0
              if(naccneu0 > ndec - 1) naccneu0 = ndec - 1
              naccneu0w = naccneu0
              nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
              if(nacccor < 0) nacccor = 0
              if(nacccor > naccrpl) nacccor = naccrpl
              if(nacccor > 0) naccneu0 = min(naccneu0 + nacccor, ndec- &
                               jsubf, ndec - jsub0, naccr1)
              if(naccneu0 < 0) naccneu0 = 0
              if(naccneu0 < naccneu0w) naccneu0 = naccneu0w
              if(iopeta /= 0 .and. naccneu0 >= naccetas) iopeta = 0
                if(naccneu0 >= minacc .and. naccneu0p >= minacc .and. &
                   naccneu0p2 >= minacc) then
                if(l > max(liplp, nbp) .and. x > SW_LITERAL(0.1e0_knd,"0.1e0")) iopint = 0
                iopleg = 0
                iopleg1 = 0
                iopeta = 0
                end if
              if(naccneu0 < minacc .and. iopeta == 0 .and. x >= SW_LITERAL(0.05e0_knd,"0.05e0")) &
                    iopeta = 1
                if(naccneu0 > naccr .or. (naccneu0 == naccr .and. naccleg &
                    == naccr .and. jflagl == 1)) then
                naccr = naccneu0
                jflagl = 0
                r2c(li) = r2nc
                ir2e(li) = ir2ne
                r2dc(li) = r2dnc
                ir2de(li) = ir2dne
                iopmatch = 0
                end if
                if(naccneu0 > minacc + 1 .and. naccneu0p > minacc + 1 .and. &
                   li > liplp + 10 .and. x >= SW_LITERAL(0.1e0_knd,"0.1e0")) then
                 istartint = 2
                 iopint = 0
                 end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
              if(knd == kindd) write(40, 820) naccneu0, r2nc, ir2ne, r2dnc, &
                                             ir2dne
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 825) naccneu0, r2nc, ir2ne, r2dnc, &
                                             ir2dne
#endif
end if
              naccneu0p2 = naccneu0p
              if(naccneu0 == 0) iopneu0 = 0
1080          continue
!
!      r2 calculation using the variable eta expansion
              if(iopneu0 /= 0 .and. iopneu0 /= 4 .and. iopeta == 0 .and. x >= &
                 SW_LITERAL(0.05e0_knd,"0.05e0") .and. naccr < minacc .and. istarteta /= 0) &
                  iopeta = 1
              if(iopneu0 == 4) iopneu0 = 1
              if(iopeta == 0 .or. naccr >= minacc .or. istarteta == 0) &
                   go to 1310
              if(.not.allocated(sneudrsv)) then
                allocate( sneudrsv(jnenmax, maxlp), ineuesv(jnenmax, maxn), sneufsv(jnenmax, maxn), &
                  sneudfsv(jnenmax, maxn), sneunsv(jnenmax, maxn), pratbsv(jnenmax, maxp), &
                  prattsv(jnenmax, maxp), pdrattsv(jnenmax, maxp))
              end if
              naccetab = 0
              iopnee = 0
              if(nee < neelow) nee = neelow
              naccetamax = 0
              neemax = nee
              naccnmax = 0
              netatry = 1
              naccd = 0
              jetam = 0
                if(ieta == 0) then
                  do jnet = 1, neta
                  ang = jnet * pi * SW_LITERAL(0.5e0_knd,"0.5e0") / (neta + 1)
                  eta(jnet) = cos(ang)
                  wmeta2(jnet) = SW_LITERAL(2.0e0_knd,"2.0e0") * (SW_LITERAL(1.0e0_knd,"1.0e0") + eta(jnet))* &
                               (sin(SW_LITERAL(0.5e0_knd,"0.5e0") * ang) ** 2)
                  xbn(jnet) = sqrt(x * x + wmeta2(jnet))
                  xln(jnet) = eta(jnet) * x / xbn(jnet)
                  end do
                  ieta = 1
                end if
              if(iopeta == 1) iopeta = 2
1090     if(iopeta == 4) go to 1320
              if(iopeta == 3) go to 1180
              etaval = eta(nee)
1100          xbninp = xbn(nee)
              netainp = 1
              etainp(1) = eta(nee)
              xlninp(1) = xln(nee)
                if(knd == kindd) then
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) limn = 2 * int(25 / (x * x) + 300 / x+ &
                                         3 * c + 10000) + 2
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limn = 2 * ((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") &
      & * maxm+ &
                                        200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x) + 2
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limn = 2 * ((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") &
      & * maxm+ &
                                        300) / x) + 2
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limn = 2 * (lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") &
      & * maxm+ &
                                        300) + 2
                end if
                if(knd == kindq) then
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) limn = 2 * int(25 / (x * x) + 400 / x+ &
                                         3 * c + 14000) + 2
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limn = 2 * ((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") &
      & * maxm+ &
                                        350) * SW_LITERAL(1.4e0_knd,"1.4e0") / x) + 2
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limn = 2 * ((lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") &
      & * maxm+ &
                                        400) / x) + 2
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limn = 2 * (lnum + c / 5 + SW_LITERAL(0.5e0_knd,"0.5e0") &
      & * maxm+ &
                                        400) + 2
                end if
              limn = limn + m
              limp = limn - m
              limpd = 2 * (lnum + int(c) + ndec)
              if(limpd > limp) limpd = limp
              if(jnen == 0) go to 1160
              jnenlim = jnen
              if(jnen > jnenmax) jnenlim = jnenmax
              limplim = limp
              limnlim = limn
                do 1150 jn = 1, jnenlim
                if(nee /= neeb(jn)) go to 1150
                if(limplim > limpsv(jn)) limplim = limpsv(jn)
                if(limnlim > limnsv(jn)) limnlim = limnsv(jn)
                  do je = 1, limpd
                  pratb(je) = pratbsv(jn, je)
                  end do
                  do je = 1, limplim
                  pratt(je) = prattsv(jn, je)
                  pdratt(je) = pdrattsv(jn, je)
                  end do
                  do je = 1, limnlim
                  sneufe(je) = sneufsv(jn, je)
                  sneudfe(je) = sneudfsv(jn, je)
                  end do
                  jelim = maxlp
                  if(maxlp > limn + 1) jelim = limn + 1
                  if(jelim > jelimsv(jn)) jelim = jelimsv(jn)
                  do 1130 je = 1, jelim
                  sneune(je) = sneunsv(jn, je)
                  sneudre(je) = sneudrsv(jn, je)
                  ineuee(je) = ineuesv(jn, je)
1130              continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
                write(40, 1140) etaval
#endif
#ifndef SWF_PRECISION_MPFR
1140            format(8x,'r2eta: reused expansion functions for eta =' &
                       ,f13.9,'.')
#endif
end if
                go to 1180
1150           continue
1160          continue
              jnen = jnen + 1
              jnencur = jnen - (jnenmax * int((jnen - 1) / jnenmax))
              neeb(jnencur) = nee
              limbesf = 4 * int(SW_CONVERT_REAL(cc * xbninp) + abs(aimag(cc * xbninp))) + 25
              call sphneu(cc, xbninp, limn, maxn, maxlp, limbesf, ndec, nex, &
                          sneufe, sneune, ineuee, sneudfe, sneudre)
                do je = 1, limn
                sneufsv(jnencur, je) = sneufe(je)
                sneudfsv(jnencur, je) = sneudfe(je)
                limnsv(jnencur) = limn
                end do
                jelim = maxlp
                if(maxlp > limn + 1) jelim = limn + 1
                  do 1170 je = 1, jelim
                  sneunsv(jnencur, je) = sneune(je)
                  sneudrsv(jnencur, je) = sneudre(je)
                  ineuesv(jnencur, je) = ineuee(je)
1170              continue
                  jelimsv(jnencur) = jelim
              iopd = 3
              call pleg_cached(m, limp, maxp, limcsav, iopd, ndec, nex, xlninp, &
                        netainp, maxt, prat, pdrat, pdnorma, ipdnorma, pnorma, &
                        ipnorma, alpha, beta, gamma, coefa, coefb, coefc, &
                        coefd, coefe)
              limcsav = max(limcsav, limp)
                do je = 1, limp
                pratt(je) = prat(1, je)
                pdratt(je) = pdrat(1, je)
                prattsv(jnencur, je) = pratt(je)
                pdrattsv(jnencur, je) = pdratt(je)
                limpsv(jnencur) = limp
                end do
              iopd = 2
              call pleg_cached(m, limpd, maxp, limcsav, iopd, ndec, nex, etainp, &
                        netainp, maxt, prat, pdrat, pdnorma, ipdnorma, pnorma, &
                        ipnorma, alpha, beta, gamma, coefa, coefb, coefc, &
                        coefd, coefe)
                do je = 1, limpd
                pratb(je) = prat(1, je)
                pratbsv(jnencur, je) = pratb(je)
                end do
              pratb(limpd + 1) = SW_LITERAL(0.0e0_knd,"0.0e0")
              pratb(limpd + 2) = SW_LITERAL(0.0e0_knd,"0.0e0")
              pratbsv(jnencur, limpd + 1) = SW_LITERAL(0.0e0_knd,"0.0e0")
              pratbsv(jnencur, limpd + 2) = SW_LITERAL(0.0e0_knd,"0.0e0")
1180          continue
              pcoefe = (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) / (xbn(nee) * xbn(nee))
              apcoef = (rm / SW_LITERAL(2.0e0_knd,"2.0e0")) * log10(pcoefe)
              ipcoefe = int(apcoef)
              pcoefe = ten ** (apcoef - ipcoefe)
              pcoefo = pcoefe * pratt(2) / pratb(2)
              ipcoefo = ipcoefe
              pdcoefe = pcoefe
              if(m /= 0) pdcoefe = -pcoefe * rm * xln(nee) * xbn(nee)* &
                          xbn(nee) / ((x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) * wmeta2(nee))
              ipdcoefe = ipcoefe
              pdcoefo = pdcoefe * pdratt(2) / pratb(2)
              ipdcoefo = ipdcoefe
              if(li < 3) go to 1190
                do jl = 3, li + ix, 2
                pcoefe = pcoefe * pratt(jl) / pratb(jl)
                iterm = log10(abs(pcoefe))
                pcoefe = pcoefe * ten ** (-iterm)
                ipcoefe = ipcoefe + iterm
                pdcoefe = pdcoefe * pdratt(jl) / pratb(jl)
                iterm = log10(abs(pdcoefe))
                pdcoefe = pdcoefe * ten ** (-iterm)
                ipdcoefe = ipdcoefe + iterm
                end do
              continue
              if(li < 4) go to 1190
                do jl = 4, li + 1 - ix, 2
                pcoefo = pcoefo * pratt(jl) / pratb(jl)
                iterm = log10(abs(pcoefo))
                pcoefo = pcoefo * ten ** (-iterm)
                ipcoefo = ipcoefo + iterm
                pdcoefo = pdcoefo * pdratt(jl) / pratb(jl)
                iterm = log10(abs(pdcoefo))
                pdcoefo = pdcoefo * ten ** (-iterm)
                ipdcoefo = ipdcoefo + iterm
                end do
1190     if(ix == 0) go to 1200
              pcoefet = pcoefo
              ipcoefet = ipcoefo
              pcoefo = pcoefo * pratt(li + 2) / pratb(li + 2)
              iterm = int(log10(abs(pcoefo)))
              pcoefo = pcoefo * ten ** (-iterm)
              ipcoefo = ipcoefo + iterm
              pdcoefet = pdcoefo
              ipdcoefet = ipdcoefo
              pdcoefo = pdcoefo * pdratt(li + 2) / pratb(li + 2)
              iterm = int(log10(abs(pdcoefo)))
              pdcoefo = pdcoefo * ten ** (-iterm)
              ipdcoefo = ipdcoefo + iterm
              go to 1210
1200          pcoefet = pcoefe
              ipcoefet = ipcoefe
              pcoefe = pcoefe * pratt(li + 2) / pratb(li + 2)
              iterm = int(log10(abs(pcoefe)))
              pcoefe = pcoefe * ten ** (-iterm)
              ipcoefe = ipcoefe + iterm
              pdcoefet = pdcoefe
              ipdcoefet = ipdcoefe
              pdcoefe = pdcoefe * pdratt(li + 2) / pratb(li + 2)
              iterm = int(log10(abs(pdcoefe)))
              pdcoefe = pdcoefe * ten ** (-iterm)
              ipdcoefe = ipdcoefe + iterm
1210          continue
                if(knd == kindd) then
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) limeta = 2 * int(25 / (x * x) + 300 / x + 3 * c+ &
                                           1250 * knd)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limeta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                          200) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limeta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                          300) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limeta = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           300)
                end if
                if(knd == kindq) then
                if(x >= SW_LITERAL(0.05e0_knd,"0.05e0")) limeta = 2 * int(25 / (x * x) + 400 / x+ &
                                           3 * c + 1250 * knd)
                if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) limeta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                          350) * SW_LITERAL(1.4e0_knd,"1.4e0") / x)
                if(x >= SW_LITERAL(0.5e0_knd,"0.5e0")) limeta = 2 * int((l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                          400) / x)
                if(x >= SW_LITERAL(1.0e0_knd,"1.0e0")) limeta = 2 * int(l - m + c / 5 + &
      & SW_LITERAL(0.5e0_knd,"0.5e0") * m+ &
                                           400)
                end if
              if(iopeta == 3 .and. naccrsav > minacc) &
                   limeta = jeta + jeta + 40+ &
                          int(sqrt(c) * (2 / min(SW_LITERAL(1.0e0_knd,"1.0e0"), x)) + 5 / x)
              if(iopeta == 3 .and. naccrsav <= minacc) &
                              limeta = jeta + jeta + 500 + c
              if(iopeta == 2) limeta = max(limeta, jeta + jeta + 500 + int(c))
              if(limeta > limp - 2) limeta = limp - 2
              if(limeta > limd) limeta = limd
              wm = wmeta2(nee)
              call r2eta(l, m, cc, x, etaval, nee, limeta, ndec, maxd, &
                         maxlp, maxn, maxp, minacc, wm, enr, sneufe, &
                         sneune, ineuee, sneudfe, sneudre, pdratt, pratb, &
                         pratt, pcoefet, ipcoefet, pdcoefet, ipdcoefet, &
                         r1cin, ir1ein, r1dcin, ir1dein, naccr1, naccrpl, &
                         naccnmax, naccr, r2ec, ir2ee, r2dec, ir2dee, nacceta, &
                         jeta, naccd)
              netatry = netatry + 1
              naccetas = nacceta
              naccetasc = min(nacceta, naccr1)
              naccrs = naccr
                if(naccetasc > naccrs .or. (naccetasc == naccrs .and. &
                   naccleg == naccrs .and. jflagl == 1)) &
                   then
                naccr = naccetasc
                naccetab = naccetasc
                jflagl = 0
                r2c(li) = r2ec
                ir2e(li) = ir2ee
                r2dc(li) = r2dec
                ir2de(li) = ir2dee
                iopmatch = 0
                end if
                if(naccetas > naccetamax) then
                neemax = nee
                naccetamax = naccetas
                jetam = jeta
                end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
1270     if(knd == kindd) write(40, 1280) naccetasc, etaval, nee, r2ec, &
                                          ir2ee, r2dec, ir2dee
#else
1270 continue
#endif
#ifndef SWF_PRECISION_MPFR
              if(knd == kindq) write(40, 1285) naccetasc, etaval, nee, r2ec, &
                                          ir2ee, r2dec, ir2dee
#endif
#ifndef SWF_PRECISION_MPFR
1280          format(15x,'r2eta accuracy = ',i2,' decimal digits; eta', &
                     ' = ',f17.14,'; nee = ',i4,/,10x,'r2 = ', f17.14, &
                     f17.14, i5, 5x,'r2d = ',f17.14, f17.14, i5)
#endif
#ifndef SWF_PRECISION_MPFR
1285          format(15x,'r2eta accuracy = ',i2,' decimal digits; eta', &
                     ' = ',f17.14,'; nee = ',i4,/,10x,'r2 = ', f33.30, &
                     f33.30, i5,/10x,'r2d = ',f33.30, f33.30, i5)
#endif
end if
              iopeta = 3
                if(naccetas < naccetamax - 2 .or. nee == 30) then
                nee = neemax - incnee
                iopeta = 2
                iplflag = 0
                go to 1310
                end if
              jetaflag = 0
                if(naccetas >= minacc) then
                jetaflag = 1
                ietacount = ietacount + 1
                if(ietacount >= 5) incnflag = 1
                  if(iplflag == 0 .and. nee > incnee + incnee) then
                  nee = nee - incnee
                  iopeta = 2
                  end if
                iplflag = 1
                go to 1320
                end if
              iopeta = 2
              if(iplflag == 1 .and. incnflag == 1 .and. netatry == 2) &
                     iopnee = 0
              ietacount = 0
              incnflag = 0
              if(iopnee == 0) go to 1290
              nee = neemax - incnee
              if(nee == 0) nee = incnee
              go to 1310
1290     if(nee == neta) go to 1300
              nee = nee + incnee
              go to 1090
1300          continue
              iopeta = 3
              if(naccetas < minacc .and. nee == neta) &
                     nee = nee - incnee
              if(naccetas < minacc) iopeta = 2
              if(naccetas < minacc) iplflag = 0
              if(naccneu0 /= 0 .and. naccetas >= naccneu0) iopneu0 = 0
1310          continue
                if(naccr < minacc .and. iopint == 0 .and. istartint /= 2 &
                     .and. li <= intlim - 5) then
                istartint = 1
                iopint = 1
                go to 780
                end if
1320          continue
                if(iopint /= 0 .and. naccint < naccr - 5 .and. naccint < &
                naccrsav - 5 .and. x > SW_LITERAL(0.1e0_knd,"0.1e0")) then
                iopint = 0
                if(li > max(nbp, liplp)) istartint = 2
                end if
              if(iopeta == 4) iopeta = 1
              if(iopint /= 0 .and. naccint > nacintsa) nacintsa = naccint
                if(l == m .and. iopint /= 0 .and. naccint == naccr) then
                if(iopeta /= 0) iflageta = 1
                iopeta = 0
                end if
                if(neemax == 30 .and. iopneu0 == 0) then
                if(istartneu0 == 1) iopneu0 = 1
                end if
              if(naccr == ndec) naccr = ndec - 1
              if(naccr > 0) go to 1330
              naccr = 0
              r2c(li) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              ir2e(li) = 0
              r2dc(li) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
              ir2de(li) = 0
1330          continue
                if(ioprad == 1) then
if (output) then
#ifndef SWF_PRECISION_MPFR
                write(20, 1340) l, r1c(li), ir1e(li), &
                     r1dc(li), ir1de(li), naccr1, ' '
#endif
#ifndef SWF_PRECISION_MPFR
1340            format(1x, i5, 2x, 2(f17.14, 1x, f17.14, i6, 2x), i2, a)
#endif
end if
                go to 1400
                end if
                if(x == SW_LITERAL(0.0e0_knd,"0.0e0")) then
if (output) then
#ifndef SWF_PRECISION_MPFR
                write(20, 1350) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                         r2c(li), ir2e(li), r2dc(li), ir2de(li), naccr, chr_e
#endif
#ifndef SWF_PRECISION_MPFR
1350            format(1x, i5, 2x, 2(f17.14, 1x, f17.14, i6, 2x),/,8x, &
                         2(f17.14, 1x, f17.14, i6, 2x), i2, a)
#endif
end if
                go to 1400
                end if
                if(ix == 0 .and. li < lipl .and. match(2) /= 0) then
                naccrps = naccr
                naccflag = 1
                iopmatchp = iopmatch
                jjflagl = 0
                if(jflagl == 1 .and. naccr == naccleg .and. naccint /= &
                       naccr) jjflagl = 1
                  if(iopmatch == 1) then
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 1360) li + m - 1, li + m
#endif
end if
                  end if
                naccrsav = naccr
                go to 1400
                end if
                if(ix == 1 .and. naccflag == 1) then
                naccflag = 0
                wronca = r1c(li - 1) * r1dc(li) * ten ** (ir1e(li - 1)+ &
                       ir1de(li))
                wroncb = r1c(li) * r1dc(li - 1)* &
                       ten ** (ir1e(li) + ir1de(li - 1))
                wronc = wronca - wroncb
                naccrp = -int(log10(abs((wronc - wront) / wront) + dec))
                if(naccrp < 0) naccrp = 0
                if(naccrp > ndec) naccrp = ndec
                nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
                if(nacccor < 0) nacccor = 0
                if(nacccor > naccrpl) nacccor = naccrpl
                naccrp = naccrp + nacccor
                naccrp = min(naccrp, naccr1p, nmatch)
                  if(iopmatchp == 1 .or. (iopmatchp == 0 .and. &
                       naccrp > naccrps)) then
                  r2c(li - 1) = r1c(li)
                  ir2e(li - 1) = ir1e(li)
                  r2dc(li - 1) = r1dc(li)
                  ir2de(li - 1) = ir1de(li)
                  jjflagl = 0
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 1360) li + m - 2, li + m - 1
#endif
#ifndef SWF_PRECISION_MPFR
                  write(40, 1395) naccrp, l - 1
#endif
end if
                  end if
                if(iopmatchp == 0 .and. naccrps >= naccrp) &
                     naccrp = naccrps
                  if(jjflagl == 1 .or. naccrp == min(naccrplp, naccr1p)) &
                      then
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1350) l - 1, r1c(li - 1), ir1e(li - 1), &
                      r1dc(li - 1), ir1de(li - 1), r2c(li - 1), ir2e(li - 1), &
                      r2dc(li - 1), ir2de(li - 1), naccrp, chr_e
#endif
end if
                  else
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1380) l - 1, r1c(li - 1), ir1e(li - 1), &
                      r1dc(li - 1), ir1de(li - 1), r2c(li - 1), ir2e(li - 1), &
                      r2dc(li - 1), ir2de(li - 1), naccrp, chr_w
#endif
end if
                  end if
                  if(iopmatch == 1) then
                  r2c(li) = -r1c(li - 1)
                  ir2e(li) = ir1e(li - 1)
                  r2dc(li) = -r1dc(li - 1)
                  ir2de(li) = ir1de(li - 1)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 1370) li + m - 1, li + m - 2
#endif
#ifndef SWF_PRECISION_MPFR
                  write(40, 1395) naccr, l
#endif
end if
                  end if
                jjflagl = 0
                if(iopmatch == 0 .and. naccr == naccleg .and. &
                    naccint /= naccr .and. jflagl == 1) jjflagl = 1
                  if(jjflagl == 1 .or. naccr == min(naccrpl, naccr1)) &
                      then
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1350) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                               r2c(li), ir2e(li), r2dc(li), ir2de(li), &
                               naccr, chr_e
#endif
end if
                  else
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1380) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                               r2c(li), ir2e(li), r2dc(li), ir2de(li), &
                               naccr, chr_w
#endif
end if
                  end if
                naccrsav = naccr
                go to 1400
                end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
1360          format(8x,'Values for r2 and r2d for ','l = ',i5, &
                     ' are given by r1 and r1d for l = ',i5)
#endif
#ifndef SWF_PRECISION_MPFR
1370          format(8x,'Values for r2 and r2d for ','l = ',i5, &
                     ' are given by -r1 and -r1d for l = ',i5)
#endif
end if
                if((jflagl == 1 .and. naccr == naccleg .and. &
                    naccr /= naccint) .or. naccr == min(naccrpl, naccr1)) &
                     then
if (output) then
#ifndef SWF_PRECISION_MPFR
                write(20, 1350) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                         r2c(li), ir2e(li), r2dc(li), ir2de(li), naccr, chr_e
#endif
end if
                else
if (output) then
#ifndef SWF_PRECISION_MPFR
                write(20, 1380) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                         r2c(li), ir2e(li), r2dc(li), ir2de(li), naccr, chr_w
#endif
#ifndef SWF_PRECISION_MPFR
1380            format(1x, i5, 2x, 2(f17.14, 1x, f17.14, i6, 2x),/,8x, &
                          2(f17.14, 1x, f17.14, i6, 2x), i2, a)
#endif
end if
                end if
              go to 1400
1390          continue
                if(ix == 1) then
                  if(min(naccrplp, naccr1p) >= nmatch - iii) then
                  naccrp = min(naccrplp, naccr1p)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 775) l - 1, naccrp
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1350) l - 1, r1c(li - 1), ir1e(li - 1), r1dc(li - 1), &
                           ir1de(li - 1), r2c(li - 1), ir2e(li - 1), r2dc(li - 1), &
                           ir2de(li - 1), naccrp, chr_e
#endif
end if
                  else
                  r2c(li - 1) = r1c(li)
                  ir2e(li - 1) = ir1e(li)
                  r2dc(li - 1) = r1dc(li)
                  ir2de(li - 1) = ir1de(li)
                  wronca = r1c(li - 1) * r2dc(li - 1) * ten ** (ir1e(li - 1)+ &
                         ir2de(li - 1))
                  wroncb = r2c(li - 1) * r1dc(li - 1)* &
                         ten ** (ir2e(li - 1) + ir1de(li - 1))
                  wronc = wronca - wroncb
                  naccrp = -int(log10(abs((wronc - wront) / wront) + dec))
                  if(naccrp < 0) naccrp = 0
                  nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
                  if(nacccor < 0) nacccor = 0
                  if(nacccor > naccrpl) nacccor = naccrpl
                  naccrp = naccrp + nacccor
                  if(naccrp > ndec - 1) naccrp = ndec - 1
                  naccrp = min(naccrp, naccr1p, nmatch)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 1395) naccrp, l - 1
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1380) l - 1, r1c(li - 1), ir1e(li - 1), r1dc(li - 1), &
                           ir1de(li - 1), r2c(li - 1), ir2e(li - 1), r2dc(li - 1), &
                           ir2de(li - 1), naccrp, chr_w
#endif
end if
                  end if
                  if(min(naccrpl, naccr1) >= nmatch - iii) then
                  naccr = min(naccrpl, naccr1)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 775) l, naccr
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1350) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                                 r2c(li), ir2e(li), r2dc(li), ir2de(li), naccr, chr_e
#endif
end if
                  else
                  r2c(li) = -r1c(li - 1)
                  ir2e(li) = ir1e(li - 1)
                  r2dc(li) = -r1dc(li - 1)
                  ir2de(li) = ir1de(li - 1)
                  wronca = r1c(li) * r2dc(li) * ten ** (ir1e(li)+ &
                         ir2de(li))
                  wroncb = r2c(li) * r1dc(li)* &
                         ten ** (ir2e(li) + ir1de(li))
                  wronc = wronca - wroncb
                  naccr = -int(log10(abs((wronc - wront) / wront) + dec))
                  if(naccr < 0) naccr = 0
                  nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
                  if(nacccor < 0) nacccor = 0
                  if(nacccor > naccrpl) nacccor = naccrpl
                  naccr = naccr + nacccor
                  if(naccr > ndec - 1) naccr = ndec - 1
                  naccr = min(naccr, naccr1, nmatch)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                  write(40, 1395) naccr, l
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
                  write(20, 1380) l, r1c(li), ir1e(li), r1dc(li), ir1de(li), &
                                 r2c(li), ir2e(li), r2dc(li), ir2de(li), &
                                 naccr, chr_w
#endif
end if
                  end if
if (output) then
#ifndef SWF_PRECISION_MPFR
1395            format(10x,'Accuracy using eigenvalue match is ',i3, &
                       ' digits for l = ',i5)
#endif
end if
                end if
1400          continue
              irtest = max(ir1e(li), ir1de(li))
                if(naccr == naccleg .and. naccrsav == nacclegp .and. li > &
                   max(liplp, nbp) .and. irtest < -10) then
                iopneu0 = 0
                end if
              ir1ep = ir1e(li)
              naccrsavp = naccrsav
              naccrsav = naccr
              naccr1p = naccr1
              naccrtp = naccrt
              naccetabp = naccetab
1405          continue
                if(ioprad == 2 .and. li <= lipl .and. &
                     match(2) /= 0) then
if (warn) then
#ifndef SWF_PRECISION_MPFR
                if(ix == 1 .and. naccrp < 6) write(60,*) &
                   ' est. acc. = ',naccrp, ' digits for m = ',m, &
                   ' l = ',l - 1,' x = ',x,' c = ',cc
#endif
#ifndef SWF_PRECISION_MPFR
                if(ix == 1 .and. naccr < 6) write(60,*) &
                  ' est. acc. = ',naccr, ' digits for m = ', &
                   m,' l = ',l,' x = ',x,' c = ',cc
#endif
end if
                end if
                if(ioprad == 2 .and. (li > lipl .or. match(2) == 0) .and. naccr < 6) then
if (warn) then
#ifndef SWF_PRECISION_MPFR
                write(60,*) ' est. acc. = ',naccr,' digits for m = ',m, &
                 ' l = ', l,' x = ',x,' c = ',cc
#endif
end if
                end if
if (warn) then
#ifndef SWF_PRECISION_MPFR
              if(ioprad == 1 .and. naccr1 < 6) write(60,*) &
                 'est. r1 acc. = ',naccr1,' digits for m = ',m,' l = ', &
                 l,' x = ',x,' c = ',cc
#endif
end if
              naccetamax = 0
              if(ioprad == 2 .and. li <= lipl .and. match(2) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. ix == 1) &
      & nar(li - 1) = naccrp
              if(ioprad == 2) nar(li) = naccr
              if(ioprad == 1) nar(li) = naccr1
              naccrp = naccr
              if(ioprad == 2) naccrplp = naccrpl
              if(ioprad == 2) naccneu0p = naccneu0
              naccrep = naccre
1410      if(ndec - jsubms - 1 < 6) then
if (warn) then
#ifndef SWF_PRECISION_MPFR
                write(60,*) ' est. MS norm acc. = ',ndec - jsubms - 1, &
                  ' digits for m = ',m,' l = ', l,' c = ',cc
#endif
end if
                end if
              if(iopang == 0) go to 1510
!
!  determine first kind oblate angular functions
              if(l == m) lims1 = 3 * ndec + int(c)
              if(l /= m) lims1 = jang + jang + 20 + c / 25
              if(lims1 > maxp) lims1 = maxp
              call s1leg(l, m, cc, iopang, iopnorm, barg, narg, lims1, ndec, nex, &
                         maxt, maxd, maxp, enr, dmlms, idmlmse, jsubms, pr, pdr, &
                         pdnorm, ipdnorm, pnorm, ipnorm, pdtempe, ipdtempe, &
                         pdtempo, ipdtempo, ptempe, iptempe, ptempo, iptempo, &
                         itestm, naccre, kindd, kindq, s1c, is1e, s1dc, is1de, &
                         naccs, naccds, jang, dmlms1, idmlms1e)
                do 1500 jarg = 1, narg
                s1(li, jarg) = s1c(jarg)
                s1d(li, jarg) = s1dc(jarg)
                is1(li, jarg) = is1e(jarg)
                is1d(li, jarg) = is1de(jarg)
                nas(li, jarg) = naccs(jarg)
                nads(li, jarg) = 0
                if(iopang == 2) nads(li, jarg) = naccds(jarg)
if (debug) then
#ifndef SWF_PRECISION_MPFR
                if(iopang == 1) write(50, 1430) barg(jarg), naccs(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
                if(iopang == 2) write(50, 1435) barg(jarg), naccs(jarg), naccds(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
1430            format(1x,'eta = ',f17.14,'   accuracy = ',i2, ' digits.')
#endif
#ifndef SWF_PRECISION_MPFR
1435            format(1x,'eta = ',f17.14,'   s1 and s1d accuracy = ',i2,' and ',i2,' digits.')
#endif
end if
if (output) then
#ifndef SWF_PRECISION_MPFR
                if(iopang == 1) write(30, 1440) barg(jarg), s1c(jarg), is1e(jarg), naccs(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
                if(iopang == 2) write(30, 1450) barg(jarg), s1c(jarg), is1e(jarg), s1dc(jarg), &
                        is1de(jarg), naccs(jarg), naccds(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
1440            format(1x, f19.14, 2x, f17.14, 1x, f17.14, 2x, i5, 2x, i2)
#endif
#ifndef SWF_PRECISION_MPFR
1450            format(1x, f19.14, 2x, f17.14, 1x, f17.14, 2x, i5, 2x, f17.14, 1x, f17.14, 2x, i5, 2x, i2,', ',i2)
#endif
end if
if (debug) then
#ifndef SWF_PRECISION_MPFR
                if(knd == kindd .and. iopang == 1) write(50, 1460) s1c(jarg), is1e(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
                if(knd == kindd .and. iopang == 2) write(50, 1470) s1c(jarg), is1e(jarg), s1dc(jarg), is1de(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
                if(knd == kindq .and. iopang == 1) write(50, 1480) s1c(jarg), is1e(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
                if(knd == kindq .and. iopang == 2) write(50, 1490) s1c(jarg), is1e(jarg), s1dc(jarg), is1de(jarg)
#endif
#ifndef SWF_PRECISION_MPFR
1460            format(12x,'s1 = ',f17.14, f17.14, 2x, i5)
#endif
#ifndef SWF_PRECISION_MPFR
1470            format(12x,'s1 = ',f17.14, 1x, f17.14, 2x, i5, 5x,'s1d = ',f17.14, 1x, f17.14, 2x, i5)
#endif
#ifndef SWF_PRECISION_MPFR
1480            format(12x,'s1 = ',f33.30, f33.30, 2x, i5)
#endif
#ifndef SWF_PRECISION_MPFR
1490            format(12x,'s1 = ',f33.30, 1x, f33.30, 2x, i5,/12x,'s1d = ',f33.30, 1x, f33.30, 2x, i5)
#endif
end if
1500            continue
1510          continue
1515      continue
          ijmax = min(lnum, limeig)
            do i = 1, ijmax - 2
              do j = i + 2, ijmax, 2
              iegch = -int(log10(abs((eig(i) - eig(j)) / eig(i)) + dec))
                if(iegch >= min(8, ieigt(i) - 1, ieigt(j) - 1)) then
if (warn) then
#ifndef SWF_PRECISION_MPFR
                write(60,*) m, cc, i + m - 1, j + m - 1,' duplicated eigenvalue'
#endif
end if
                end if
              end do
            end do
1540      continue
        continue
        return
        end subroutine
!
!
        subroutine s1leg (l, m, cc, iopang, iopnorm, barg, narg, lims1, ndec, &
                          nex, maxt, maxd, maxp, enr, dmlms, idmlmse, &
                          jsubms, pr, pdr, pdnorm, ipdnorm, pnorm, ipnorm, &
                          pdtempe, ipdtempe, pdtempo, ipdtempo, ptempe, &
                          iptempe, ptempo, iptempo, itestm, naccre, kindd, &
                          kindq, s1c, is1e, s1dc, is1de, naccs, naccds, jang, &
                          dmlms1, idmlms1e)
!
!  purpose:     To calculate the oblate angular functions of the first
!               kind and their first derivatives with respect to eta.
!
!  parameters:
!
!     input :   l       : l
!               m       : m
!               cc      : complex c
!               iopang  : index = 1 when angular functions of the
!                         first kind are calculated; = 2 when the
!                         first derivatives with respect to eta are
!                         also calculated
!               iopnorm : = 1 when the angular functions (and
!                         first derivatives) are scaled by the
!                         square root of the normalization of the
!                         corresponding Legendre function, giving them
!                         unity norm; iopnorm = 0 otherwise
!               barg    : array of eta values for which angular
!                         functions are desired
!               narg    : number of eta values
!               lims1   : approximately twice the maximum number
!                         of terms available to be taken in the
!                         sums
!               ndec    : number of decimal digits available in
!                         real arithmetic
!               nex     : maximum exponent in real arithmetic
!               maxt    : dimension of barg, pdnorm, ipdnorm, pnorm,
!                         ipnorm, pdtempe, ipdtempe, pdtempo, ipdtempo,
!                         ptempe, iptempe, ptempo, iptempo, s1c, is1e,
!                         s1dc, is1de, and naccs arrays. first dimension
!                         of the doubly dimensioned arrays pr and pdr
!               maxd    : dimension of enr array
!               maxp    : second dimension of pr and pdr arrays
!               enr     : array of d coefficient ratios
!               dmlmse  : characteristic of the d coefficient with
!                         index l - m when using Meixner-Schafke
!                         normalization for the angular functions
!               idmlmse : exponent associated with dmsnorm
!               jsubms  : effective subtraction error in calculating
!                         the Meixner-Schafke normalization
!               pr      : array of ratios of successive first kind
!                         associated Legendre functions of the same
!                         parity
!               pdr     : array of ratios of successive derivatives of
!                         first kind associated Legendre functions of
!                         the same parity
!               pdnorm  : array of characteristics of the first
!                         derivatives of associated Legendre functions
!                         of the first kind of order m and degree m
!               ipdnorm : array of exponents corresponding to pdnorm
!               pnorm   : array of characteristics of the associated
!                         Legendre functions of the first kind of order
!                         m and degree m
!               ipnorm  : array of exponents corresponding to pnorm
!               pdtempe : storage array of characteristics of the ratio
!                         of the first derivative of the associated
!                         Legendre function of order m and degree l - 2
!                         or l - 1, depending on whether l - m is even
!                         or odd, to the first derivative of the
!                         function of order m and degree m
!               ipdtempe: array of exponents corresponding to pdtempe
!               pdtempo : storage array of characteristics of the ratio
!                         of the first derivative of the associated
!                         Legendre function of order m and degree l - 2
!                         or l - 1, depending on whether l - m is odd
!                         or even, to the first derivtive of the
!                         function of order m and degree m
!               ipdtempo: array of exponents corresponding to pdtempo
!               ptempe  : storage array of characteristics of the ratio
!                         of the associated Legendre function of order
!                         m and degree l - 2 or l - 1, depending on
!                         whether l - m is even or odd, to the function
!                         of order m and degree m
!               iptempe : array of exponents corresponding to ptempe
!               ptempo  : storage array of characteristics of the ratio
!                         of the associated Legendre function of order
!                         m and degree l - 2 or l - 1, depending on
!                         whether l - m is odd or even, to the
!                         function of order m and degree m
!               iptempo : array of exponents corresponding to ptempo
!               itestm  : number of leading decimal digits of agreement
!                         between the forward and the reverse recursion
!                         involved in calculation of the d coefficients
!               naccre  : estimated accuracy of the eigenvalue
!               kindd   : number of bytes for real data in double
!                         precision
!               kindq   : number of bytes for real data in quadruple
!                         precision
!
!
!     output:   s1c    : array of characteristics of oblate
!                        angular functions of the first kind
!               is1e   : array of exponents of oblate angular
!                        functions of the first kind
!               s1dc   : array of characteristics of derivative with
!                        respect to eta of oblate angular functions
!                        of the first kind
!               is1de  : array of exponents of derivatives with respect
!                        to eta of oblate angular functions of first
!                        kind
!               naccs  : array of integer estimates of the number of
!                        accurate decimal digits in the values obtained
!                        for s1
!               naccds : array of integer estimates of the number of
!                        accurate decimal digits in the values obtained
!                        for s1d
!               jang   : maximum value of the index j in the forward
!                        sum for r1 and r1d, i.e., the highest enr(j)
!                        used
!               dmlms1  : characteristic of the d coefficient with index
!                         l - m when the angular functions have unity
!                         norm
!               idmlms1e: exponent associated with dmlms1
!
    integer :: iacc, idmlms1e, idmlmse, ifactor, iopang, iopnorm, is1, is1d, iterm, itestm
    integer :: ix, ixx, ixx2, j, ja, jang, jj, jlow, jsubms, k
    integer :: kflag, kindd, kindq, l, lflag, lim, lims1, lm2, m, maxd
    integer :: maxp, maxt, naccre, narg, ndec, nex, nfac
!
!  real(knd) scalars and arrays
        SW_REAL adec, aj, dcon, dec, factor, fterm, rm2, rm2m1, rm2m3, &
                  rm2p1, ten, teste, testeo
        SW_REAL barg(maxt), pdr(maxt, maxp), pdnorm(maxt), &
                  pnorm(maxt), pr(maxt, maxp), pdtemp(maxt), ptemp(maxt), &
                  pdtempe(maxt), ptempe(maxt), pdtempo(maxt), ptempo(maxt)
!
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, dnew, dnewd, dmlms, dmlms1, dold, doldd, s1, s1d
        SW_COMPLEX enr(maxd), s1c(maxt), s1dc(maxt)
!
!  integer arrays
        integer ipdnorm(maxt), ipnorm(maxt), ipdtemp(maxt), iptemp(maxt), &
                ipdtempe(maxt), iptempe(maxt), ipdtempo(maxt), &
                iptempo(maxt), is1de(maxt), is1e(maxt), naccs(maxt), &
                naccds(maxt)
!
        s1dc = 0
        is1de = 0
        naccds = 0
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        dec = ten ** (-ndec - 1)
        dcon = dec
        adec = SW_LITERAL(1000.0e0_knd,"1000.0e0") * dec
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** nfac
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        kflag = 0
        rm2 = m + m
        rm2m1 = m + m - 1
        rm2p1 = m + m + 1
        rm2m3 = m + m - 3
        if(l > (m + 1)) go to 30
          do 20 k = 1, narg
          if(pnorm(k) == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 20
          if(l == (m + 1)) go to 10
          ptempe(k) = pr(k, 1)
          iptempe(k) = 0
          pdtempe(k) = pdr(k, 1)
          ipdtempe(k) = 0
          ptemp(k) = ptempe(k)
          pdtemp(k) = pdtempe(k)
          iptemp(k) = 0
          ipdtemp(k) = 0
          go to 20
10        ptempo(k) = pr(k, 2)
          iptempo(k) = 0
          pdtempo(k) = pdr(k, 2)
          ipdtempo(k) = 0
          ptemp(k) = ptempo(k)
          pdtemp(k) = pdtempo(k)
          iptemp(k) = 0
          ipdtemp(k) = 0
20        continue
30      continue
        lm2 = (l - m) / 2
        ix = l - m - 2 * lm2
        ixx = ix - 1
        ixx2 = ixx + 2
        if(l < (m + 2)) go to 110
          do 100 k = 1, narg
          if(pnorm(k) == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 100
          if(ix /= 0) go to 60
          ptempe(k) = ptempe(k) * pr(k, l - m + 1)
            if(abs(ptempe(k)) > SW_LITERAL(1.0e+10_knd,"1.0e+10")) then
            ptempe(k) = ptempe(k) * (SW_LITERAL(1.0e-10_knd,"1.0e-10"))
            iptempe(k) = iptempe(k) + 10
            end if
          ptemp(k) = ptempe(k)
          iptemp(k) = iptempe(k)
          if(abs(barg(k)) < adec) go to 100
          pdtempe(k) = pdtempe(k) * pdr(k, l - m + 1)
            if(abs(pdtempe(k)) > SW_LITERAL(1.0e+10_knd,"1.0e+10")) then
            pdtempe(k) = pdtempe(k) * (SW_LITERAL(1.0e-10_knd,"1.0e-10"))
            ipdtempe(k) = ipdtempe(k) + 10
            end if
          pdtemp(k) = pdtempe(k)
          ipdtemp(k) = ipdtempe(k)
          go to 100
60    if(abs(barg(k)) < adec) go to 80
          ptempo(k) = ptempo(k) * pr(k, l - m + 1)
            if(abs(ptempo(k)) > SW_LITERAL(1.0e+10_knd,"1.0e+10")) then
            ptempo(k) = ptempo(k) * (SW_LITERAL(1.0e-10_knd,"1.0e-10"))
            iptempo(k) = iptempo(k) + 10
            end if
          ptemp(k) = ptempo(k)
          iptemp(k) = iptempo(k)
80        pdtempo(k) = pdtempo(k) * pdr(k, l - m + 1)
            if(abs(pdtempo(k)) > SW_LITERAL(1.0e+10_knd,"1.0e+10")) then
            pdtempo(k) = pdtempo(k) * (SW_LITERAL(1.0e-10_knd,"1.0e-10"))
            ipdtempo(k) = ipdtempo(k) + 10
            end if
          pdtemp(k) = pdtempo(k)
          ipdtemp(k) = ipdtempo(k)
100        continue
110     continue
        lim = lims1 / 2 - ix
        jlow = lm2 + 1
        jang = 0
!
!  compute the associated Legendre function normalization factor
        factor = SW_LITERAL(1.0e0_knd,"1.0e0")
        ifactor = 0
        if(iopnorm == 0) go to 210
        if(m == 0) go to 170
          do 160 j = 1, m
          aj = j
          factor = factor * (aj + aj) * (aj + aj - SW_LITERAL(1.0e0_knd,"1.0e0"))
            if(factor > teste) then
            factor = factor * testeo
            ifactor = ifactor + nfac
            end if
160       continue
170   if(l == m) go to 190
          do 180 j = 1, l - m
          aj = j
          factor = factor * (rm2 + aj) / (aj)
            if(factor > teste) then
            factor = factor * testeo
            ifactor = ifactor + nfac
            end if
180       continue
190     continue
        factor = factor * SW_LITERAL(2.0e0_knd,"2.0e0") / (l + l + SW_LITERAL(1.0e0_knd,"1.0e0"))
          if(2 * (ifactor / 2) /= ifactor) then
          factor = factor * ten
          ifactor = ifactor - 1
          end if
        factor = sqrt(factor)
        ifactor = ifactor / 2
        iterm = int(log10(factor))
        factor = factor * (ten ** (-iterm))
        ifactor = ifactor + iterm
        dmlms1 = dmlms / factor
        idmlms1e = idmlmse - ifactor
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(knd == kindd) write(50, 200) factor, ifactor
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindq) write(50, 205) factor, ifactor
#endif
#ifndef SWF_PRECISION_MPFR
200     format(1x,'square root of Legendre norm = ',e23.14, 2x, i5)
#endif
#ifndef SWF_PRECISION_MPFR
205     format(1x,'square root of Legendre norm = ',e39.30, 2x, i5)
#endif
end if
210     continue
!
!  compute the angular function s1
          do 380 k = 1, narg
          if(pnorm(k) == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 220
          if((ix == 1) .and. (abs(barg(k)) < adec)) go to 220
          if(((abs(abs(barg(k)) - SW_LITERAL(1.0e0_knd,"1.0e0"))) < adec) &
                .and. (m /= 0)) go to 220
          go to 230
220       s1c(k) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          is1e(k) = 0
          naccs(k) = ndec
          go to 300
230       dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          s1 = dold
          is1 = 0
          fterm = s1
          lflag = 0
            do 240 j = jlow, lim
            dnew = dold * enr(j) * pr(k, j + j + ixx2)
            s1 = s1 + dnew
            if(abs(s1) > fterm) fterm = abs(s1)
            if(abs(dnew / s1) < dcon) go to 250
              if(abs(s1) > teste) then
              s1 = s1 * testeo
              dnew = dnew * testeo
              fterm = fterm * testeo
              is1 = is1 + nfac
              kflag = 1
              end if
            dold = dnew
240         continue
250    if(j > jang) jang = j
if (debug) then
#ifndef SWF_PRECISION_MPFR
          write(50, 260) barg(k), j
#endif
#ifndef SWF_PRECISION_MPFR
260       format(8x,'s1 calculation for eta = ',f17.14,' converged in ', &
                 i6,' terms.')
#endif
end if
          if(lm2 < 1 .or. kflag == 1) go to 280
          dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          j = lm2
            do 270 jj = 1, lm2
            dnew = dold / (pr(k, j + j + ixx2) * enr(j))
            s1 = s1 + dnew
            if(abs(s1) > fterm) fterm = abs(s1)
            if(abs(dnew / s1) < dcon) go to 280
            dold = dnew
            j = j - 1
270         continue
280       s1c(k) = s1 * dmlms * ptemp(k) * pnorm(k) / factor
          if(abs(s1c(k)) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(s1c(k))))
          if(abs(s1c(k)) == SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = 0
          s1c(k) = s1c(k) * (ten ** (-iterm))
          is1e(k) = is1 + iptemp(k) + ipnorm(k) + iterm - ifactor + idmlmse
          if(abs(s1c(k)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 290
          s1c(k) = s1c(k) * ten
          is1e(k) = is1e(k) - 1
290       continue
          if(abs(s1) == SW_LITERAL(0.0e0_knd,"0.0e0")) naccs(k) = 0
            if(abs(s1) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
            iacc = int(log10(abs((fterm) / (s1))))
            if(iacc < 0) iacc = 0
            if(iacc > ndec) iacc = ndec
            naccs(k) = min(ndec - 2, naccre - 1, itestm - 1, &
                     ndec - 1 - jsubms) - iacc
            if(naccs(k) < 0) naccs(k) = 0
            end if
          if(naccs(k) > 0) go to 300
          naccs(k) = 0
          naccds(k) = 0
          s1c(k) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          is1e(k) = 0
          s1dc(k) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          is1de(k) = 0
          go to 380
!
!       compute the first derivative of the angular function when
!       iopang equals 2
300    if(iopang /= 2) go to 380
          if(pnorm(k) == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 310
          if((ix == 0) .and. (abs(barg(k)) < adec)) go to 310
          if(((abs(abs(barg(k)) - SW_LITERAL(1.0e0_knd,"1.0e0"))) < adec) .and. (m /= 0) &
               .and. (m /= 2)) go to 310
          go to 320
310       s1dc(k) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          is1de(k) = 0
          naccds(k) = ndec
          go to 370
320       doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          s1d = doldd
          is1d = 0
          if(l == 0) s1d = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          fterm = s1d
            do 330 j = jlow, lim
            dnewd = doldd * enr(j) * pdr(k, j + j + ixx2)
            s1d = s1d + dnewd
            if(abs(s1d) > fterm) fterm = abs(s1d)
            if(abs(dnewd / s1d) < dcon) go to 340
              if(abs(s1d) > teste) then
              s1d = s1d * testeo
              dnewd = dnewd * testeo
              fterm = fterm * testeo
              is1d = is1d + nfac
              end if
            doldd = dnewd
330         continue
!  At eta=0 an odd-parity value vanishes, but its derivative still needs
!  the full series. Retain that length when choosing the next degree's limit.
340    jang = max(jang, j)
    if(lm2 < 1 .or. kflag == 1) go to 360
          doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          j = lm2
          ja = lm2
          if(m == 0 .and. ix == 0) ja = lm2 - 1
          if(ja == 0) go to 360
            do 350 jj = 1, ja
            dnewd = doldd / (pdr(k, j + j + ixx2) * enr(j))
            s1d = s1d + dnewd
            if(abs(s1d) > fterm) fterm = abs(s1d)
            if(abs(dnewd / s1d) < dcon) go to 360
            doldd = dnewd
            j = j - 1
350         continue
360       s1dc(k) = s1d * dmlms * pdtemp(k) * pdnorm(k) / factor
          if(abs(s1dc(k)) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(s1dc(k))))
          if(abs(s1dc(k)) == SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = 0
          s1dc(k) = s1dc(k) * ten ** (-iterm)
          is1de(k) = is1d + ipdtemp(k) + ipdnorm(k) + iterm - ifactor + idmlmse
          naccds(k) = 0
            if(abs(s1d) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
            iacc = int(log10(abs((fterm) / (s1d))))
            if(iacc < 0) iacc = 0
            if(iacc > ndec) iacc = ndec
            naccds(k) = min(ndec - 2, naccre - 1, itestm - 1, &
                      ndec - 1 - jsubms) - iacc
            if(naccds(k) < 0) naccds(k) = 0
            end if
          if(abs(s1dc(k)) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 370
          s1dc(k) = s1dc(k) * ten
          is1de(k) = is1de(k) - 1
370       continue
          if(naccds(k) == 0) s1dc(k) = &
      & SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          if(naccds(k) == 0) is1de(k) = 0
380       continue
        return
        end subroutine
!
!
        subroutine r1bes(l, m, cc, x, limr1, ndec, maxd, enr, maxj, maxn, maxlp, &
                         nex, iflag, sbesf, sbesdf, sbesn, ibese, sbesdr, &
                         prat1, pcoefn, ipcoefn, dmfnorm, idmfe, ir1ep, r1c, &
                         ir1e, r1dc, ir1de, jbes, nsub, ndsub)
!
!  purpose:     To calculate the oblate radial function of the
!               first kind and its first derivative with respect
!               to x, using the traditional expansion of spherical
!               Bessel functions of the first kind with argument
!               c*x, i.e., with eta = 1.
!
!  parameters:
!
!     input:    l      : l
!               m      : m
!               cc     : omplex c
!               x      : x
!               limr1  : approximately twice the maximum number of
!                        terms available to be taken in the series
!               ndec   : number of decimal digits available in
!                        real arithmetic
!               maxd   : dimension of enr array
!               enr    : d coefficient ratios
!               maxj   : dimension of sbesf and sbesdf arrays
!               maxn   : dimension of prat1 array
!               maxlp  : dimension of the sbesdr, sbesn, and ibese
!                        arrays
!               nex    : maximum exponent available in real(knd)
!                        arithmetic
!               iflag  : integer = 1 if forward series not needed;
!                        =0 if the forward series is computed
!               sbesf  : array of ratios of successive first kind
!                        spherical Bessel functions of the same parity
!               sbesdf : array of ratios of successive derivatives of
!                        first kind spherical Bessel functions of the
!                        same parity
!               sbesn  : array of characteristics for Bessel functions
!               ibese  : array of exponents corresponding to sbesn
!               sbesdr : value of ratio of first derivative of
!                        spherical Bessel function to the corresponding
!                        Bessel function
!               prat1  : array of ratios of successive coefficients in
!                        r1 and r1d sum
!               pcoefn : characteristic of coefficient for term in both
!                        r1 and r1d sums that contains Bessel function
!                        of order l
!               ipcoefn: exponent (to the base 10) corresponding to
!                        pcoefn
!               dmfnorm: characteristic of Morse-Feshbach normalization
!                        sum of the d coefficients. equal to the
!                        reciprocal of the value of the d coefficient
!                        d(n = l - m) using this normalization for the
!                        angular functions
!               idmfe  : exponent associated with dmfnorm
!               ir1ep  : exponent for the value of r1 for l-1
!
!     output  : r1c    : characteristic of oblate radial function
!                        of the first kind
!               ir1e   : exponent of oblate radial function of the
!                        first kind
!               r1dc   : characteristic of derivative with respect
!                        to x of oblate radial function of the first
!                        kind
!               ir1de  : exponent of derivative with respect to x of
!                        oblate radial function of the first kind
!               jbes   : maximum value of the index j in the forward
!                        sum for r1 and r1d, i.e., the highest enr(j)
!                        used
!               nsub   : subtraction error in calculating r1
!               ndsub  : subtraction error in calculating r1d
!
    integer :: idmfe, iflag, ipcoefn, ir1de, ir1e, ir1ea, ir1ep, ir1tope, iterm, ix
    integer :: j, jbes, jflag, jj, jterms, jtop, kflag, l, lim, limr1
    integer :: lm2, m, maxd, maxj, maxlp, maxn, mml, n1i, n1r, ndec
    integer :: ndsub, ndsub1i, ndsub1r, ndsubi, ndsubr, nex, nfac, nsub, nsuba, nsubai
    integer :: nsubar, nsubi, nsubr
!
!  real(knd) scalars and arrays
        SW_REAL dec, em, pcoefn, r1dcoef, sposr, sposi, sposar, sposai, &
                  sdposr, sdposi, ten, teste, testeo, x, x2
        SW_REAL prat1(maxn)
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, coef, dmfnorm, dnew, dnewd, dold, doldd, r1c, r1ca, &
                     r1dc, r1temp, r1tempa, r1dtemp, r1dtempa, r1top, r1topa, &
                     r1dtop, term
        SW_COMPLEX enr(maxd), sbesdf(maxj), sbesdr(maxlp), sbesf(maxj), &
                     sbesn(maxlp)
!
!  integer array
        integer ibese(maxlp)
!
!  convergence ratio dec is set according to the requested accuracy
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        dec = ten ** (-ndec - 1)
        lm2 = (l - m) / 2
!
!  ix=0 for l-m even, ix=1 for l-m odd
        ix = l - m - 2 * lm2
        lim = limr1 / 2 - ix
        nfac = nex / 2
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** nfac
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        ir1tope = 0
        mml = m + m - 1 + ix
        em = m
        jflag = 0
        kflag = 0
        nsuba = 0
        x2 = x * x
        term = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        r1dcoef = -em / (x * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")))
        coef = -(sbesn(m + 2) / (sbesn(m + 1) * sbesdr(m + 1)))* &
             ten ** (ibese(m + 2) - ibese(m + 1))
        r1topa = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sposar = SW_LITERAL(0.0e0_knd,"0.0e0")
        sposai = SW_LITERAL(0.0e0_knd,"0.0e0")
!
!  forward summation of numerator series for both r1 and r1d
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = dold
        sposr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sdposr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sposi = SW_LITERAL(0.0e0_knd,"0.0e0")
        sdposi = SW_LITERAL(0.0e0_knd,"0.0e0")
        r1top = dold
        r1dtop = doldd
          if(lm2 == 0 .and. ix == 0) then
          jflag = 1
          r1topa = -x2
          sposar = SW_LITERAL(0.0e0_knd,"0.0e0")
          sposai = SW_LITERAL(0.0e0_knd,"0.0e0")
          r1dtop = coef
          sdposr = SW_LITERAL(0.0e0_knd,"0.0e0")
          sdposi = SW_LITERAL(0.0e0_knd,"0.0e0")
          if(SW_CONVERT_REAL(coef) > SW_LITERAL(0.0e0_knd,"0.0e0")) sdposr = SW_CONVERT_REAL(coef)
          if(aimag(coef) > SW_LITERAL(0.0e0_knd,"0.0e0")) sdposi = aimag(coef)
          end if
          if(iflag == 1) then
if (debug) then
#ifndef SWF_PRECISION_MPFR
          write(40, 10)
#endif
#ifndef SWF_PRECISION_MPFR
10        format(8x,'r1bes: forward series not used.')
#endif
end if
          jtop = lm2
          go to 50
          end if
          do 20 j = lm2 + 1, lim
          jj = j + j + ix
          dnew = -dold * enr(j) * sbesf(jj + m) * prat1(jj + 1)
          dnewd = -doldd * enr(j) * sbesdf(jj + m) * prat1(jj + 1)
          r1top = r1top + dnew
          r1dtop = r1dtop + dnewd
            if(jflag == 1) then
            r1topa = r1topa + dnew
            if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposar = sposar + SW_CONVERT_REAL(dnew)
            if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposai = sposai + aimag(dnew)
            end if
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposr = sposr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposi = sposi + aimag(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sdposr = sdposr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sdposi = sdposi + aimag(dnewd)
          if((abs(dnew / r1top) + abs(dnewd / r1dtop)) < dec) go to 30
            if(abs(r1top) > teste) then
            r1top = r1top * testeo
            dnew = dnew * testeo
            sposr = sposr * testeo
            sposi = sposi * testeo
            r1dtop = r1dtop * testeo
            dnewd = dnewd * testeo
            sdposr = sdposr * testeo
            sdposi = sdposi * testeo
            ir1tope = ir1tope + nfac
            kflag = 1
              if(jflag == 1) then
              r1topa = r1topa * testeo
              sposar = sposar * testeo
              sposai = sposai * testeo
              end if
            end if
          dold = dnew
          doldd = dnewd
20        continue
30      continue
        jtop = min(j, lim)
        jterms = jtop - lm2
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 40) lim, jterms
#endif
#ifndef SWF_PRECISION_MPFR
40      format(8x,'r1bes: ',i6,' total terms ', &
               'available; forward series converged in ',i6,' terms.')
#endif
end if
50  continue
!
!  backward summation of numerator series for r1 and r1d
        if(lm2 < 1 .or. kflag == 1) go to 80
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 70 j = lm2, 1,-1
          jj = j + j + ix
          dnew = -dold / (sbesf(jj + m) * prat1(jj + 1) * enr(j))
          dnewd = -doldd / (sbesdf(jj + m) * prat1(jj + 1) * enr(j))
            if(j == 1 .and. ix == 0) then
            jflag = 1
            term = -x2 * dnew
            r1topa = r1top + term
            dnewd = coef * dnewd
            if(SW_CONVERT_REAL(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposar = sposar + SW_CONVERT_REAL(term)
            if(aimag(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposai = sposai + aimag(term)
            end if
          r1top = r1top + dnew
          r1dtop = r1dtop + dnewd
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposr = sposr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposi = sposi + aimag(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sdposr = sdposr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sdposi = sdposi + aimag(dnewd)
          if(j == 1) go to 80
          if((abs(dnew / r1top) + abs(dnewd / r1dtop)) < dec) go to 80
            if(abs(r1top) > teste) then
            r1top = r1top * testeo
            dnew = dnew * testeo
            ir1tope = ir1tope + nfac
            r1dtop = r1dtop * testeo
            dnewd = dnewd * testeo
            sposr = sposr * testeo
            sposi = sposi * testeo
            sdposr = sdposr * testeo
            sdposi = sdposi * testeo
            iflag = 1
            if(sposr < abs(SW_CONVERT_REAL(r1top) * dec)) &
                 sposr = abs(SW_CONVERT_REAL(r1top)) * dec
            if(sposi < abs(aimag(r1top) * dec)) &
                 sposi = abs(aimag(r1top)) * dec
            if(sdposr < abs(SW_CONVERT_REAL(r1dtop) * dec)) &
                 sdposr = abs(SW_CONVERT_REAL(r1dtop)) * dec
            if(sdposi < abs(aimag(r1dtop) * dec)) &
                 sdposi = abs(aimag(r1dtop)) * dec
            end if
60        dold = dnew
          doldd = dnewd
70        continue
80        continue
        nsubr = 0
        if(sposr /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. SW_CONVERT_REAL(r1top) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
      & nsubr= &
               int(log10(sposr / abs(SW_CONVERT_REAL(r1top))))
        if(nsubr < 0) nsubr = 0
        if(nsubr > ndec) nsubr = ndec
        nsubi = 0
        if(sposi /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(r1top) /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsubi= &
               int(log10(sposi / abs(aimag(r1top))))
        if(nsubi < 0) nsubi = 0
        if(nsubi > ndec) nsubi = ndec
        nsubar = 0
        nsubai = 0
          if(jflag == 1) then
          if(SW_CONVERT_REAL(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposar = sposar + SW_CONVERT_REAL(term)
          nsubar = 0
          if(sposar /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. SW_CONVERT_REAL(r1topa) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
             nsubar = int(log10(sposar / abs(SW_CONVERT_REAL(r1topa))))
          if(nsubar < 0) nsubar = 0
          if(nsubar > ndec) nsubar = ndec
          nsubai = 0
          if(aimag(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sposai = sposai + aimag(term)
          if(sposai /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(r1topa) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
             nsubai = int(log10(sposai / abs(aimag(r1topa))))
          if(nsubai < 0) nsubai = 0
          if(nsubai > ndec) nsubai = ndec
          end if
        ndsubr = 0
        if(sdposr /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. SW_CONVERT_REAL(r1dtop) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
              ndsubr = int(log10(sdposr / abs(SW_CONVERT_REAL(r1dtop))))
        if(ndsubr < 0) ndsubr = 0
        if(ndsubr > ndec) ndsubr = ndec
        ndsubi = 0
        if(sdposi /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(r1dtop) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
              ndsubi = int(log10(sdposi / abs(aimag(r1dtop))))
        if(ndsubi < 0) ndsubi = 0
        if(ndsubi > ndec) ndsubi = ndec
!
!  compute r1 and r1d
        r1temp = r1top * sbesn(l + 1) * pcoefn / dmfnorm
        iterm = 0
        if(abs(r1temp) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r1temp)))
        ir1e = ir1tope + ibese(l + 1) + ipcoefn - idmfe + iterm
        r1c = r1temp * (ten ** (-iterm))
        if(abs(r1c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 90
        r1c = r1c * ten
        ir1e = ir1e - 1
90      continue
          if(jflag == 0) then
          r1ca = r1c
          ir1ea = ir1e
          else
          r1tempa = r1topa * sbesn(l + 1) * pcoefn / dmfnorm
          iterm = 0
          if(abs(r1tempa) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r1tempa)))
          ir1ea = ir1tope + ibese(l + 1) + ipcoefn - idmfe + iterm
          r1ca = r1tempa * (ten ** (-iterm))
          end if
        continue
        r1dtemp = r1dcoef * r1ca
        r1dtempa = (cc * r1dtop * sbesn(l + 1) * sbesdr(l + 1) * pcoefn/ &
                  dmfnorm) * ten ** (ibese(l + 1) + ipcoefn + ir1tope - idmfe- &
                  ir1ea)
        r1dc = r1dtemp + r1dtempa
        ndsub1r = 0
        if(SW_CONVERT_REAL(r1dtemp) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. SW_CONVERT_REAL(r1dc) /= &
      & SW_LITERAL(0.0e0_knd,"0.0e0")) &
          ndsub1r = int(log10(abs(SW_CONVERT_REAL(r1dtemp) / SW_CONVERT_REAL(r1dc))))
        if(ndsub1r < 0) ndsub1r = 0
        if(ndsub1r > ndec) ndsub1r = ndec
        ndsub1i = 0
        if(aimag(r1dtemp) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(r1dc) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
         ndsub1i = int(log10(abs(aimag(r1dtemp) / aimag(r1dc))))
        if(ndsub1i < 0) ndsub1i = 0
        if(ndsub1i > ndec) ndsub1i = ndec
        n1r = 0
        if(SW_CONVERT_REAL(r1dtemp) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. SW_CONVERT_REAL(r1dtempa) /= &
      & SW_LITERAL(0.0e0_knd,"0.0e0")) &
         n1r = int(log10(abs(SW_CONVERT_REAL(r1dtemp) / SW_CONVERT_REAL(r1dtempa))))
        if(n1r > 0 .and. jflag == 1) ndsubr = max(nsubar, ndsubr - n1r)+ &
                ndsub1r
        if(n1r <= 0 .and. jflag == 1) ndsubr = max(ndsubr, nsubar + n1r)+ &
                ndsub1r
        if(n1r > 0 .and. jflag == 0) ndsubr = max(nsubr, ndsubr - n1r) + ndsub1r
        if(n1r <= 0 .and. jflag == 0) ndsubr = max(ndsubr, nsubr + n1r) + ndsub1r
        if(ndsubr > ndec) ndsubr = ndec
        n1i = 0
        if(aimag(r1dtemp) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(r1dtempa) /= &
           SW_LITERAL(0.0e0_knd,"0.0e0")) &
         n1i = int(log10(abs(aimag(r1dtemp) / aimag(r1dtempa))))
        if(n1i > 0 .and. jflag == 1) ndsubi = max(nsubai, ndsubi - n1i)+ &
                ndsub1i
        if(n1i <= 0 .and. jflag == 1) ndsubi = max(ndsubi, nsubai + n1i)+ &
                ndsub1i
        if(n1i > 0 .and. jflag == 0) ndsubi = max(nsubi, ndsubi - n1i) + ndsub1i
        if(n1i <= 0 .and. jflag == 0) ndsubi = max(ndsubi, nsubi + n1i) + ndsub1i
        if(ndsubi > ndec) ndsubi = ndec
100     iterm = 0
        if(abs(r1dc) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r1dc)))
        ir1de = ir1ea + iterm
    r1dc = r1dc * ten ** (-iterm)
        if(abs(r1dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 110
        r1dc = r1dc * ten
        ir1de = ir1de - 1
110     continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(nsubr + ndsubr > 0) write(40, 120) nsubr, ndsubr
#endif
#ifndef SWF_PRECISION_MPFR
120     format(15x,'sub. errors in the real parts of the num.', &
               ' of r1 and r1d are ',i2,' and ',i2,' digits.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(nsubi + ndsubi > 0) write(40, 125) nsubi, ndsubi
#endif
#ifndef SWF_PRECISION_MPFR
125     format(15x,'sub. errors in the imag. parts of the num.', &
               ' of r1 and r1d are ',i2,' and ',i2,' digits.')
#endif
end if
        jbes = jtop
        nsub = max(nsubr, nsubi)
        ndsub = max(ndsubr, ndsubi)
130     return
        end subroutine
!
!
        subroutine r1eta (l, m, cc, x, eta, nee, limeta, ndec, nex, maxd, maxlp, &
                          maxj, maxp, minacc, wm, enr, sbesf, sbesn, ibese, &
                          sbesdf, sbesdr, pdratt, pratb, pratt, pcoefn, &
                          ipcoefn, pdcoefn, ipdcoefn, ir1ep, r1c, ir1e, &
                          r1dc, ir1de, naccs1, naccs2, jeta)
!
!  purpose:     To calculate the oblate radial function of the
!               first kind and its first derivative with respect
!               to x, using an expansion of spherical Bessel
!               functions.
!
!  parameters:
!
!     input:    l       : l
!               m       : m
!               cc      : complex c
!               x       : x
!               eta     : value for eta used in calculation
!               nee     : index in the array of eta values in the main
!                         program that corresponds to the value of eta
!                         used in r1eta calculations
!               limeta  : maximum number of terms available in the sums
!                         for r1 and r1d
!               ndec    : number of decimal digits available in
!                         real arithmetic
!               nex     : maximum exponent available in real(knd)
!                         arithmetic
!               maxd    : dimension of enr array
!               maxlp   : maximum  l value desired; dimension
!                         of the sbesn, sbesdr, and ibese arrays
!               maxj    : dimension of sbesf and sbesdf arrays
!               maxp    : dimension of pdratt, pratb, and pratt arrays
!               minacc  : minimum number of accurate decimal digits
!                         that are requested
!               wm      : value of 1 - eta*eta computed in a way that
!                         avoids the subtraction error that would occur
!                         if it were computed directly when eta is near
!                         unity
!                         subtraction error that would occur
!               enr     : array of ratios of successive d coefficients
!               sbesf   : array of ratios of successive spherical
!                         Bessel functions of the same parity
!               sbesn   : array of characteristics for Bessel functions
!               ibese   : array of exponents corresponding to sbesn
!               sbesdf  : array of ratios of successive first
!                         derivatives of spherical Bessel functions of
!                         the same parity
!               sbesdr  : array of ratios of first derivatives of the
!                         spherical Bessel functions to the
!                         corresponding functions
!               pdratt  : array of ratios of successive first
!                         derivatives of the associated Legendre
!                         functions of the first kind of the same parity
!                         (used in numerator series)
!               pratb   : array of ratios of successive associated
!                         Legendre functions of the first kind of the
!                         same parity (used in denominator series)
!               pratt   : array of ratios of successive associated
!                         Legendre functions of the first kind of the
!                         same parity (used in numerator series)
!               pcoefn  : characteristic of the ratio of the numerator
!                         and denominator associated Legendre functions
!                         of the first kind of order m and degree l
!               ipcoefn : exponent corresponding to pcoefn
!               pdcoefn : characteristic of the ratio of the first
!                         derivative of the associated Legendre function
!                         of the first kind in the numerator and the
!                         associated Legendre function of the first kind
!                         in the denominator, both of order m and
!                         degree l
!               ipdcoefn: exponent corresponding to pdcoefn
!               ir1ep   : exponent for the value of r1 for l-1
!
!     output:   r1c     : characteristic of the radial function of the
!                         first kind
!               irie    : exponent corresponding to r1c
!               r1dc    : characteristic of the first derivative with
!                         respect to x of the radial function of the
!                         first kind
!               ir1de   : exponent corresponding to r1dc
!               naccs1  : larger of (1) the subtraction error for either
!                         the real or imaginary part of the numerator
!                         series for r1, whichever one has the larger
!                         magnitude and (2) the subtraction error for
!                         either the real or imaginary part of the
!                         denominator series, whichever one has the
!                         larger magnitude
!               naccs2  : larger of (1) the subtraction error for either
!                         the real or imaginary part of the numerator
!                         series for r1d, whichever one has the larger
!                         magnitude and (2) the subtraction error for
!                         either the real or imaginary part of the
!                         denominator series, whichever one has the
!                         larger magnitude
!               jeta    : maximum number of terms taken in the numerator
!                         and denominator sums for r1 and r1d
!
    integer :: idenom, iflag, ipcoefn, ipdcoefn, ir1de, ir1e, ir1ep, ir1tempe, iterm, ix
    integer :: j, jden, jeta, jj, jnum, l, lim, limeta, lm2, m
    integer :: maxd, maxj, maxlp, maxp, minacc, naccns1i, naccns1r, naccns2i, naccns2r, naccs1
    integer :: naccs2, ndec, ndens, ndensi, ndensr, nee, nex, nfac
#ifdef SWF_PRECISION_MPFR
    SW_REAL :: dnewdsum, dnewsum, doldd
#else
    ! Preserve the native default-real temporaries used by the original recurrence.
    real(kind=kind(1.0)) :: dnewdsum, dnewsum, doldd
#endif
!
!  real(knd) scalars and arrays
        SW_REAL dec, eta, etas, pcoefn, pdcoefn, r1dcoef1, rm, rm2, &
                  sumdnpr, sumdnpi, sumdpr, sumdpi, sumnpr, sumnpi, ten, &
                  test, testd, teste, testeo, wm, xet, xets, x
        SW_REAL pratb(maxp), pratt(maxp), pdratt(maxp)
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, denom, dnew, dnewd, dnewd1, dnewd2, dold, doldd1, &
                     doldd2, reld12, r1c, r1dc, r1dcoef2, r1dtemp, &
                     r1temp
        SW_COMPLEX enr(maxd), sbesdr(maxlp), sbesn(maxlp), sbesf(maxj), &
                     sbesdf(maxj)
!
!  integer arrays
        integer ibese(maxlp)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        dec = ten ** (-ndec - 2)
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** nfac
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        ir1tempe = 0
        iflag = 1
        rm = m
        etas = eta * eta
        xet = sqrt(x * x + wm)
        xets = xet * xet
        r1dcoef1 = eta * wm / (xets * xet)
        r1dcoef2 = cc * x / xet
        reld12 = (r1dcoef2 / r1dcoef1) * sbesdr(l + 1) * (pcoefn/ &
               pdcoefn) * ten ** (ipcoefn - ipdcoefn)
        rm2 = rm * SW_LITERAL(2.0e0_knd,"2.0e0")
        lm2 = (l - m) / 2
!
!  ix = 0 for l-m even; ix = 1 for l-m odd
        ix = l - m - 2 * lm2
        lim = limeta / 2 - ix
!
!  compute radial function of the first kind and its first derivative
!
!  backward series for denominator
        idenom = 0
        denom = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumdpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumdpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if (lm2 == 0) go to 20
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 10 j = lm2, 1,-1
          jj = j + j + ix
          dnew = dold / (pratb(jj + 1) * enr(j))
          denom = denom + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpr = sumdpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpi = sumdpi + aimag(dnew)
          if(abs(dnew / denom) < dec) go to 20
          dold = dnew
10        continue
20      continue
!
!  forward series for denominator
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 30 j = lm2 + 1, lim
          jj = j + j + ix
          dnew = dold * enr(j) * pratb(jj + 1)
          denom = denom + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpr = sumdpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpi = sumdpi + aimag(dnew)
          if(abs(dnew / denom) < dec) go to 40
            if(abs(denom) > teste) then
            denom = denom * testeo
            dnew = dnew * testeo
            sumdpr = sumdpr * testeo
            sumdpi = sumdpi * testeo
            idenom = idenom + nfac
            end if
25        dold = dnew
30        continue
40      continue
        jden = j
        ndensr = 0
        if(sumdpr / SW_CONVERT_REAL(denom) /= SW_LITERAL(0.0e0_knd,"0.0e0")) ndensr= &
                                    int(log10(abs(sumdpr / SW_CONVERT_REAL(denom))))
        if(ndensr < 0) ndensr = 0
        if(ndensr > ndec) ndensr = ndec
        ndensi = 0
        if(sumdpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) ndensi = int(log10(abs(sumdpi/ &
                 aimag(denom))))
        if(ndensi < 0) ndensi = 0
        if(ndensi > ndec) ndensi = ndec
        iterm = int(log10(abs(denom)))
        idenom = idenom + iterm
        denom = denom * ten ** (-iterm)
          if(abs(SW_CONVERT_REAL(denom)) > abs(aimag(denom))) then
          ndens = ndensr
          else
          ndens = ndensi
          end if
!
!  backward series for numerator
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd1 = dold
        doldd2 = reld12
        r1temp = dold
        sumnpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumnpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        r1dtemp = doldd2
        sumdnpr = SW_LITERAL(0.0e0_knd,"0.0e0")
        sumdnpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(SW_CONVERT_REAL(doldd2) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpr = SW_CONVERT_REAL(doldd2)
        if(aimag(doldd2) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpi = aimag(doldd2)
        if(l /= 0) r1dtemp = r1dtemp + &
      & SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        if(l /= 0) sumdnpr = sumdnpr + &
      & SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        jj = 0
        if(lm2 == 0) go to 60
          do 50 j = lm2, 1,-1
          jj = j + j + ix
          dnew = -dold / (sbesf(jj + m) * pratt(jj + 1) * enr(j))
          dnewd1 = -doldd1 / (sbesf(jj + m) * pdratt(jj + 1) * enr(j))
          dnewd2 = -doldd2 / (sbesdf(jj + m) * pratt(jj + 1) * enr(j))
          r1temp = r1temp + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpr = sumnpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpi = sumnpi + aimag(dnew)
          dnewd = dnewd1 + dnewd2
          r1dtemp = r1dtemp + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpr = sumdnpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpi = sumdnpi + aimag(dnewd)
          if(abs(dnew / r1temp) + abs(dnewd / r1dtemp) < dec) go to 60
          if(abs(r1temp) < teste) go to 45
          r1temp = r1temp * testeo
          dnew = dnew * testeo
          ir1tempe = ir1tempe + nfac
          r1dtemp = r1dtemp * testeo
          dnewd1 = dnewd1 * testeo
          dnewd2 = dnewd2 * testeo
          sumnpr = sumnpr * testeo
          sumnpi = sumnpi * testeo
          iflag = 0
          if(sumnpr < abs(SW_CONVERT_REAL(r1temp) * dec)) &
             sumnpr = abs(SW_CONVERT_REAL(r1temp)) * dec
          if(sumnpi < abs(aimag(r1temp) * dec)) &
             sumnpi = abs(aimag(r1temp)) * dec
          sumdnpr = sumdnpr * testeo
          sumdnpi = sumdnpi * testeo
          if(sumdnpr < abs(SW_CONVERT_REAL(r1dtemp) * dec)) &
             sumdnpr = abs(SW_CONVERT_REAL(r1dtemp)) * dec
          if(sumdnpi < abs(aimag(r1dtemp) * dec)) &
             sumdnpi = abs(aimag(r1dtemp)) * dec
45        dold = dnew
          doldd1 = dnewd1
          doldd2 = dnewd2
50      continue
60      continue
        if(m == 0 .and. jj == 2) r1dtemp = r1dtemp - dnewd1
!
!  forward series for numerator
          if(iflag == 0) then
          j = lm2
          go to 130
          end if
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd1 = dold
        doldd2 = reld12
        test = SW_LITERAL(1.0_knd,"1.0")
        testd = SW_LITERAL(1.0_knd,"1.0")
        dnewsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        dnewdsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = reld12
        if(l /= 0) doldd = reld12 + SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 110 j = lm2 + 1, lim - 1
          jj = j + j + ix
          dnew = -dold * enr(j) * sbesf(jj + m) * pratt(jj + 1)
          dnewd1 = -doldd1 * enr(j) * sbesf(jj + m) * pdratt(jj + 1)
          dnewd2 = -doldd2 * enr(j) * sbesdf(jj + m) * pratt(jj + 1)
          r1temp = r1temp + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpr = sumnpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpi = sumnpi + aimag(dnew)
          if(abs(dnew) /= SW_LITERAL(0.0e0_knd,"0.0e0")) test = abs(dnew / r1temp)
          dnewd = dnewd1 + dnewd2
          r1dtemp = r1dtemp + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpr = sumdnpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpi = sumdnpi + aimag(dnewd)
          if(abs(dnewd) /= SW_LITERAL(0.0e0_knd,"0.0e0")) testd = abs(dnewd / r1dtemp)
          if(test < dec .and. testd < dec) go to 130
            if(abs(r1temp) > teste) then
            r1temp = r1temp * testeo
            dnew = dnew * testeo
            sumnpr = sumnpr * testeo
            sumnpi = sumnpi * testeo
            ir1tempe = ir1tempe + nfac
            r1dtemp = r1dtemp * testeo
            sumdnpr = sumdnpr * testeo
            sumdnpi = sumdnpi * testeo
            dnewd1 = dnewd1 * testeo
            dnewd2 = dnewd2 * testeo
            end if
          dold = dnew
          doldd1 = dnewd1
          doldd2 = dnewd2
110       continue
130     jnum = j
        naccns1r = 0
        if(sumnpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns1r = int(log10(abs(sumnpr/ &
                                         SW_CONVERT_REAL(r1temp))))
        if(naccns1r < 0) naccns1r = 0
        if(naccns1r > ndec) naccns1r = ndec
        naccns1i = 0
        if(sumnpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns1i = int(log10(abs(sumnpi/ &
                                         aimag(r1temp))))
        if(naccns1i < 0) naccns1i = 0
        if(naccns1i > ndec) naccns1i = ndec
        naccns2r = 0
        if(sumdnpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns2r = int(log10(abs(sumdnpr/ &
                                         SW_CONVERT_REAL(r1dtemp))))
        if(naccns2r < 0) naccns2r = 0
        if(naccns2r > ndec) naccns2r = ndec
        naccns2i = 0
        if(sumdnpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns2i = int(log10(abs(sumdnpi/ &
                                         aimag(r1dtemp))))
        if(naccns2i < 0) naccns2i = 0
        if(naccns2i > ndec) naccns2i = ndec
!
!  combining results to form the radial function characteristics
!  r1c and r1dc and corresponding exponents ir1e and ir1de
        r1c = r1temp * sbesn(l + 1) * pcoefn / denom
          if(abs(SW_CONVERT_REAL(r1temp)) > abs(aimag(r1temp))) then
          naccs1 = max(naccns1r, ndens)
          else
          naccs1 = max(naccns1i, ndens)
          end if
        iterm = 0
        if(abs(r1c) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r1c)))
        ir1e = ir1tempe + ibese(l + 1) + ipcoefn - idenom + iterm
        r1c = r1c * ten ** (-iterm)
        r1dc = (r1dcoef1 * r1dtemp * sbesn(l + 1) * pdcoefn / denom)* &
             ten ** (ibese(l + 1) + ipdcoefn - idenom - ir1e + ir1tempe)
          if(abs(SW_CONVERT_REAL(r1dtemp)) > abs(aimag(r1dtemp))) then
          naccs2 = max(naccns2r, ndens)
          else
          naccs2 = max(naccns2i, ndens)
          end if
        iterm = 0
        if(abs(r1dc) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r1dc)))
        ir1de = ir1e + iterm
    r1dc = r1dc * ten ** (-iterm)
        ir1e = ir1e
        ir1de = ir1de
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 140) jnum, jden, lim
#endif
#ifndef SWF_PRECISION_MPFR
140     format(8x,'r1eta: numerator, denominator converged in ', &
               i6,' ,',i6,' terms; ',i6,' terms available.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(naccns1r + naccns1i > 0) write(40, 150) naccns1r, naccns1i
#endif
#ifndef SWF_PRECISION_MPFR
150     format(15x,'subt. errors in the real and imag. parts of', &
               ' r1 numer. are ',i2,' and ',i2,' digits.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(naccns2r + naccns2i > 0) write(40, 155) naccns2r, naccns2i
#endif
#ifndef SWF_PRECISION_MPFR
155     format(15x,'subt. errors in the real and imag. parts of', &
               ' r1d numer. are ',i2,' and ',i2,' digits.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(ndensr + ndensi > 0) write(40, 160) ndensr, ndensi
#endif
#ifndef SWF_PRECISION_MPFR
160     format(15x,'subt. errors in the real and imag. parts of', &
               ' the denom. are ',i2,' and ',i2,' digits')
#endif
end if
        if(abs(r1c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 170
        r1c = r1c * ten
        ir1e = ir1e - 1
170     continue
        if(abs(r1dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 180
        r1dc = r1dc * ten
        ir1de = ir1de - 1
180     continue
190     jeta = max(jden, jnum)
        return
        end subroutine
!
!
        subroutine r2int (l, m, cc, x, limint, ndec, nex, maxd, enr, dc01, idc01, &
                          maxint, maxmp, maxlp, intlim, rpint1, rpint2, &
                          pint1, pint2, pint3, pint4, norme, pnorm, ipnorm, &
                          coefme, coefmo, ipint, r2c, ir2e, r2dc, ir2de, jint, &
                          coefn, icoefn, isub, isubd)
!
!
!  purpose:     To calculate values of the radial function of the
!               second kind and its first derivative using an integral
!               representation of the radial functions in terms of the
!               angular function of the first kind together with a
!               Neumann function kernal. The angular function is
!               expanded in a series of associated Legendre functions.
!               Gaussian quadrature is used (in subroutine pint) to
!               evaluate the resulting integrals involving associated
!               Legendre functions times the Neumann function kernel.
!               This subroutine performs the summation of the
!               integrals times d coefficients to obtain r2 and r2d.
!
!  parameters:
!
!     input:    l      : l
!               m      : m
!               cc     : complex c
!               x      : x
!               limint : approximately twice the maximum number of
!                        terms available to be taken in the series
!               ndec   : number of decimal digits available in
!                        real arithmetic
!               nex    : maximum exponent in real(knd) arithmetic
!               maxd   : dimension of enr array
!               enr    : d coefficient ratios
!               dc01   : characteristic of the first d coefficient,
!                        either d0 or d1, depending on whether l-m
!                        is even or odd
!               idc01  : exponent (base 10) of the first d coefficient
!               maxint : dimension of pint and rpint arrays
!               maxmp  : dimension of norme array
!               maxlp  : dimension of the pnorm and ipnorm arrays
!               intlim : highest order of Legendre function for which
!                        integrals are not totally inaccurate due to
!                        subtraction errors in their calculation.
!                        series for calculating r2 and r2d will not
!                        include contributions from terms involving
!                        integrals above order intlim
!               rpint1 : arrays of ratios of successive integrals of
!                        either the first or the third kind, depending
!                        on whether l-m is even or odd
!               rpint2 : array of ratios of successive integrals of
!                        either the second or the fourth kind,
!                        depending on whether l-m is even or odd
!               pint1  : array of scaled values for the integrals of
!                        the first kind
!               pint2  : array of scaled values for the integrals of
!                        the second kind
!               pint3  : array of scaled values for the integrals of
!                        the third kind
!               pint4  : array of scaled values for the integrals of
!                        the fourth kind
!               norme  : exponent used to scale the Neumann function
!                        of order m involved in the integrals
!               pnorm  : array of characteristics of the scaling factors
!                        used for the associated Legendre functions in
!                        the integrals to avoid overflow
!               ipnorm : array of exponents (base 10) corresponding to
!                        pnorm
!               coefme : coefficient used to multiply r2 to get one of
!                        the two contributions to r2d when l-m is even
!               coefmo : coefficient used to multiply r2 to get one of
!                        the two contributions to r2d when l-m is odd
!               ipint  : equal to zero the first time r2int is called;
!                        equal to unity otherwise
!
!     output:   r2c    : characteristic of oblate radial function
!                        of the second kind
!               ir2e   : exponent of oblate radial function of the
!                        second kind
!               r2dc   : characteristic of derivative with respect
!                        to x of oblate radial function of the second
!                        kind
!               ir2de  : exponent of derivative with respect to x of
!                        oblate radial function of the second kind
!               jint   : maximum value of the index j in the forward
!                        sum for r2 and r2d, i.e., the highest enr(j)
!                        used
!               coefn  : characteristic of coefficient that is only
!                        calculated once (for l = m) and is then
!                        used for all values of l
!               icoefn : exponent for coefn
!               isub   : larger of the subtraction error in the real
!                        and imginary parts of r2
!               isubd  : larger of the subtraction error in the real
!                        and imaginary parts of r2d
!
    integer :: i, icoefl, icoefn, idc01, iflag, intlim, ipint, ir2de, ir2e, isub
    integer :: isubd, isubdi, isubdr, isubi, isubr, iterm, ix, ixx, ixx2, j
    integer :: jint, jj, jlow, jsuba, jsubb, jterm, l, lim, limint, lm2
    integer :: m, maxd, maxint, maxlp, maxmp, ndec, nex, nfac, norme
!
!  real(knd) scalars and arrays
        SW_REAL  coefa, coefn, coefme, coefmo, dec, dcon, ri, rm, rm2, &
                   r2dposr, r2dposi, r2posr, r2posi, ten, teste, testeo, x
        SW_REAL pnorm(maxlp)
!
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, coefl, dnew, dnewd, dold, doldd, dc01, r2c, r2dc, &
                      r2dtemp, r2temp, rs
        SW_COMPLEX enr(maxd), pint1(maxint), pint2(maxint), &
                      pint3(maxint), pint4(maxint), rpint1(maxint), &
                      rpint2(maxint)
!
!  integer arrays
        integer ipnorm(maxlp)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** (nfac)
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        rm = m
        rm2 = rm + rm
        lm2 = (l - m) / 2
        ix = l - m - 2 * lm2
        ixx = ix - 1
        ixx2 = ixx + 2
        lim = limint / 2 - ix - 1
        if(limint > intlim - 2) lim = intlim / 2 - ix - 1
!
!  compute the leading coefficient
        if(ipint /= 0) go to 20
        icoefn = norme
        coefn = SW_LITERAL(0.5e0_knd,"0.5e0")
        if(m == 0) go to 20
          do 10 i = 1, m
          ri = i
      coefn = coefn / (ri + ri)
            if(coefn < testeo) then
            coefn = coefn * teste
            icoefn = icoefn - nfac
            end if
10      continue
          iterm = int(log10(abs(coefn)))
          coefn = coefn * ten ** (-iterm)
          icoefn = icoefn + iterm
20      continue
        if(ix == 0) coefa = (rm2 + SW_LITERAL(1.0e0_knd,"1.0e0")) * coefn
        if(ix == 1) coefa = (rm2 + SW_LITERAL(3.0e0_knd,"3.0e0")) * coefn
        if((ix == 0) .and. (2 * (lm2 / 2) /= lm2)) coefa = -coefa
        if((ix == 1) .and. (2 * ((l - m - 1) / 4) /= (l - m - 1) / 2)) coefa = -coefa
    coefl = coefa / dc01
        icoefl = -idc01 + icoefn
        dec = ten ** (-ndec - 1)
        dcon = dec
        jlow = lm2 + 1
!
!  compute the integrals involving the angular functions by summing
!  d coefficients times corresponding integrals of Legendre
!  functions
!
!  forward summation of series for r2 and r2d
        iflag = 0
        jint = lim
        r2temp = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        r2dtemp = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        r2posr = SW_LITERAL(0.0e0_knd,"0.0e0")
        r2posi = SW_LITERAL(0.0e0_knd,"0.0e0")
        r2dposr = SW_LITERAL(0.0e0_knd,"0.0e0")
        r2dposi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(jlow > lim) go to 40
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        r2dtemp = doldd
        r2temp = dold
        r2posr = SW_LITERAL(1.0e0_knd,"1.0e0")
        r2posi = SW_LITERAL(0.0e0_knd,"0.0e0")
        r2dposr = SW_LITERAL(1.0e0_knd,"1.0e0")
        r2dposi = SW_LITERAL(0.0e0_knd,"0.0e0")
          do 30 j = jlow, lim
          dnew = dold * enr(j) * rpint1(j + j + ixx2)
          dnewd = doldd * enr(j) * rpint2(j + j + ixx2)
          r2temp = r2temp + dnew
          r2dtemp = r2dtemp + dnewd
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2posr = r2posr + SW_CONVERT_REAL(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2dposr = r2dposr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2posi = r2posi + aimag(dnew)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2dposi = r2dposi + aimag(dnewd)
          if((abs(dnew / r2temp) + abs(dnewd / r2dtemp)) < dcon) go to 40
          dold = dnew
          doldd = dnewd
30        continue
!
!  backward summation of series for r2 and r2d
40      jint = min(j, lim)
        if(j == 0) jint = lim
        if(lm2 < 1 .or. iflag == 1) go to 70
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        j = lm2
          do 60 jj = 1, lm2
          dnew = dold / (rpint1(j + j + ixx2) * enr(j))
          dnewd = doldd / (rpint2(j + j + ixx2) * enr(j))
          if(j > lim) go to 50
          r2temp = r2temp + dnew
          r2dtemp = r2dtemp + dnewd
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2posr = r2posr + SW_CONVERT_REAL(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2dposr = r2dposr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2posi = r2posi + aimag(dnew)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) r2dposi = r2dposi + aimag(dnewd)
          if((abs(dnew / r2temp) + abs(dnewd / r2dtemp)) < dcon) go to 70
50        dold = dnew
          doldd = dnewd
          j = j - 1
60        continue
70      continue
        isubr = 0
        if(r2posr /= SW_LITERAL(0.0e0_knd,"0.0e0")) isubr = int(log10(abs(r2posr/ &
                                      SW_CONVERT_REAL(r2temp)) + dec))
        if(isubr < 0) isubr = 0
        if(isubr > ndec) isubr = ndec
        isubdr = 0
        if(r2dposr /= SW_LITERAL(0.0e0_knd,"0.0e0")) isubdr = int(log10(abs(r2dposr/ &
                                        SW_CONVERT_REAL(r2dtemp)) + dec))
        if(isubdr < 0) isubdr = 0
        if(isubdr > ndec) isubdr = ndec
        isubi = 0
        if(r2posi /= SW_LITERAL(0.0e0_knd,"0.0e0")) isubi = int(log10(abs(r2posi/ &
                                      aimag(r2temp)) + dec))
        if(isubi < 0) isubi = 0
        if(isubi > ndec) isubi = ndec
        isubdi = 0
        if(r2dposi /= SW_LITERAL(0.0e0_knd,"0.0e0")) isubdi = int(log10(abs(r2dposi/ &
                                        aimag(r2dtemp)) + dec))
        if(isubdi < 0) isubdi = 0
        if(isubdi > ndec) isubdi = ndec
        isub = isubr
          if(aimag(r2temp) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(r2temp) / SW_CONVERT_REAL(r2temp))))
          if(iterm < 0) isub = max(isubr, isubi + iterm)
          if(iterm > 0) isub = max(isubi, isubr - iterm)
          end if
        isubd = isubdr
          if(aimag(r2dtemp) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(r2dtemp) / SW_CONVERT_REAL(r2dtemp))))
          if(iterm < 0) isubd = max(isubdr, isubdi + iterm)
          if(iterm > 0) isubd = max(isubdi, isubdr - iterm)
          end if
    r2temp = r2temp * coefl * pnorm(l - m + 1)
        if(ix == 0) r2temp = r2temp * pint1(l - m + 1)
        if(ix == 1) r2temp = x * r2temp * pint3(l - m + 1)
        iterm = 0
        if(abs(r2temp) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r2temp)))
        ir2e = iterm + ipnorm(l - m + 1) + icoefl
        r2c = r2temp * ten ** (-iterm)
        if(abs(r2c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 80
        r2c = r2c * ten
        ir2e = ir2e - 1
80  r2dtemp = -r2dtemp * coefl * pnorm(l - m + 1) * cc * x
        rs = r2dtemp
        if(ix == 0) r2dtemp = r2dtemp * pint2(l - m + 1) + r2temp * coefme
        if(ix == 1) r2dtemp = r2dtemp * pint4(l - m + 1) * x + r2temp * coefmo
        jsuba = 0
        if(ix == 0 .and. m /= 0) jsuba = int(log10(abs(r2temp * coefme/ &
                                     r2dtemp) + dec))
        if(ix == 1) jsuba = int(log10(abs(r2temp * coefmo / r2dtemp) + dec))
        jsubb = 0
        if(ix == 0 .and. m /= 0) jsubb = int(log10(abs(rs * pint2(l - m + 1)/ &
                                     r2dtemp) + dec))
        if(ix == 1) jsubb = int(log10(abs(rs * x * pint4(l - m + 1) / r2dtemp)+ &
                           dec))
        if(m /= 0 .or. ix == 1) isubd = max(isub + jsuba, isubd + jsubb, 0)
        if(isubd > ndec) isubd = ndec
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 90) jint, lim, isub, isubd
#endif
#ifndef SWF_PRECISION_MPFR
90      format(8x,'r2int: converged in ',i5,' terms; 'i5, &
               ' available; ',i2,' and ',i2,' digits of sub. error' &
               ' in r2 and r2d')
#endif
end if
        jterm = 0
        if(abs(r2dtemp) /= SW_LITERAL(0.0e0_knd,"0.0e0")) jterm = int(log10(abs(r2dtemp)))
        ir2de = jterm + ipnorm(l - m + 1) + icoefl
        r2dc = r2dtemp * ten ** (-jterm)
        if(abs(r2dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 100
        r2dc = r2dc * ten
        ir2de = ir2de - 1
100     continue
        return
        end subroutine
!
!
        subroutine r2leg (l, m, cc, x, lnum, minacc, limleg, limdr, iflagp, ndec, &
                          nex, maxd, maxmp, maxpdr, maxdr, maxq, enr, enrneg, &
                          drhor, nsdrhor1, nsdrho, dc01, idc01, dneg, idneg, &
                          nsdneg, dfnorm, idfe, dmfnorm, idmfe, prx, pdrx, qdr, &
                          qdqr, qdm1, iqdm1, qdl, iqdl, qr, qm1, iqm1, ql, iql, &
                          fajo, ifajo, ifsub, jsub, termpq, itermpq, ioppsum, &
                          iopqnsum, r1c, ir1e, r1dc, ir1de, naccr1, naccrpl, &
                          itestm, r2c, ir2e, r2dc, ir2de, jleg, jlegp, jflagl, &
                          naccleg, kflagl, nsubleg, nsubdleg, nacccor)
!
!  purpose:     To evaluate the oblate radial function of the
!               second kind and its first derivative with respect
!               to x using the traditional expansion in associated
!               Legendre functions.
!
!  parameters:
!
!     input :   l       : l
!               m       : m
!               c       : complex c
!               x       : radial coordinate x
!               lnum    : number of l values desired
!               minacc  : desired accuracy in decimal digits
!               limleg  : approximately twice the maximum number
!                         of terms available to be taken in qsum,
!                         (sum involving q's time d coefficients)
!               limdr   : maximum number of terms available to be
!                         taken in psum (sum involving p's time
!                         d rho coefficients)
!               iflagp  : integer flag set = 1 if psum series converges
!                         fully; set = 0 otherwise
!               ndec    : number of decimal digits available in
!                         real arithmetic
!               nex     : maximum exponent is real(knd) arithmetic
!               maxd    : dimension of enr array
!               maxmp   : dimension of enrneg array
!               maxpdr  : dimension of prx and pdrx arrays
!               maxdr   : dimension of drhor array
!               maxq    : dimension of qr and qdr arrays
!               enr     : array of d coefficient ratios
!               enrneg  : array of d coefficient ratios with
!                         negative subscripts
!               drhor   : array of d rho coefficient ratios
!               nsdrhor1: subtraction error in the step calculating
!                         drhor(1) from drhor(2)
!               nsdrho  : subtraction error in calculating drhor(1)
!               dc01    : characteristic of the ratio of the first d
!                         coefficient with nonnegative subscript, either
!                         d0 or d1 depending on whether l-m is even or
!                         odd, to the d coefficient with subscript l - m
!               idc01   : exponent (base 10) corresponding to dc01
!               dneg    : characteristic of the ratio of the d
!                         coefficient with subscript -2m+ix to the
!                         d coefficient with subscript ix, where
!                         ix = 0 or 1 depending on whether l - m
!                         is even or odd
!               idneg   : exponent corresponding to dneg
!               nsdneg  : subtraction error in calculating dneg
!               dfnorm  : characteristic of Flammer normalization sum of
!                         d coefficients. equal to the reciprocal of
!                         the value of the d coefficient d(n = l - m)
!                         using this normalization for the angular
!                         functions
!               idfe    : exponent associated with dfnorm
!               dmfnorm : characteristic of Morse-Feshbach normalization
!                         sum of the d coefficients. equal to the
!                         reciprocal of the value of the d coefficient
!                         d(n = l - m) using this normalization for the
!                         angular functions
!               idmfe   : exponent associated with dmfnorm
!               prx     : ratios of successive Legendre functions of
!                         the first kind of the same parity
!               pdrx    : ratios of successive first derivatives of
!                         Legendre functions of the first kind of the
!                         same parity
!               qdr     : ratios of first derivatives of successive
!                         Legendre functions of the second kind
!               qdqr    : array of ratios of derivatives of associated
!                         Legendre functions of the second kind to the
!                         corresponding Legendre function for degrees
!                         from -m to m-1c
!               qdm1    : characteristic of the first derivative of
!                         the associated Legendre function of the second
!                         kind with order m and degree m-1
!               iqdm1   : exponent corresponding to qdm1
!               qdl     : array of characteristics of the first
!                         derivatives of the associated Legendre
!                         functions of the second kind with order m
!                         and degrees from m to m+lnum-1, scaled by
!                                        -m/2
!                         (2m-1)!!(x*x+1)
!               iqdl    : array of exponents corresponding to qdl
!               qr      : array of ratios of successive associated
!                         Legendre functions of the second kind
!               qm1     : characteristic of the associated Legendre
!                         function of the second kind with order m
!                         and degree m-1
!               iqm1    : exponent corresponding to qm1
!               ql      : array of characteristics of the associated
!                         Legendre function of the second kind with
!                         order m and degrees from m to m+lnum-1
!                                                  -m/2
!                         scaled by (2m-1)!!(x*x+1)
!               iql     : array of exponents corresponding to ql
!               fajo    : characteristic of the joining factor of the
!                         second kind
!               ifajo   : exponent corresponding to fajo
!               ifsub   : subtraction error in forming fajo coming from
!                         dfnorm, dmfnorm, and dneg
!               jsub    : larger of the subtraction errors for the
!                         Flammer and the Morse and Feshbach
!                         normalizations
!               termpq  : characteristic of the relative size of the
!                         maximum terms in the positive degree q series
!                         and the p series used to calculate r2 and r2d
!               itermpq : exponent corresponding to termpq
!               ioppsum : integer flag = 0 if psum need not be computed
!                         since its contribution to r2 and r2d is
!                         negligible; = 1 if psum is computed
!               iopqnsum: integer flag = 0 if qnsum need not be computed
!                         since its contribution to r2 and r2d is
!                         negligible; = 1 if qnsum is computed
!               r1c     : characteristic of the radial function of the
!                         first kind
!               ir1e    : exponent corresponding to r1c
!               r1dc    : characteristic of the first derivative of the
!                         radial function of the first kind
!               ir1de   : exponent corresponding to r1dc
!               naccr1  : estimated accuracy of r1c and r1dc
!               naccrpl : degree in decimal digits that r2 = ir1 and
!                         r2d = ir1d
!               itestm  : number of digits of match between the forward
!                         and backward recursions in calculating enr
!
!     output:   r2c     : characteristic of oblate
!                         radial function of the second kind
!               ir2e    : exponent of oblate radial function of the
!                         second kind
!               r2dc    : characteristic of derivative with
!                         respect to x of oblate radial function
!                         of the second kind
!               ir2de   : exponent of derivative with respect to x of
!                         oblate radial function of second kind
!               jleg    : maximum number of terms taken in qsum
!               jlegp   : maximum number of terms taken in psum
!               jflagl  : equal to 1 if a more accurate value
!                         for the leading coefficient drhor(1)
!                         in psum is obtained using the Wronskian;
!                         equal to 0 otherwise.
!               naccleg : Wronskian estimate if jflagl = 0; estimate
!                         of accuracy when jflag1 = 1
!               kflagl  : equal to one if either qsum or psum
!                         becomes so large that the summation
!                         is exited and r2 and r2d are set equal
!                         to 10.0e0_knd**nex; equal to 0 otherwise
!               nsubleg : subtraction error in decimal digits
!                         in the calculation of r2c
!               nsubdleg: subtraction error in decimal digits
!                         in the calculation of r2dc
!               nacccor : subtraction error in forming Wronskian
!                         using r2 and r2d obtained in r2leg
!
    integer :: idc01, idfe, idmfe, idneg, idnegjf, iflag2, iflagp, ifsub, imxp, ioppsum
    integer :: iopqnsum, ipdsum, ipsum, iqdm1, iqdsum, iqm1, iqndsum, iqnsum, iqsum, ir1de
    integer :: ir1e, ir2de, ir2e, iterm, itermpq, itestm, ix, ixx, j, j2
    integer :: jflag, jflagl, jj, jleg, jlegp, jlegpd, jlegpf, jlow, jnleg, jsub
    integer :: kflagl, l, lim1, lim2, limdr, limleg, lm2, lnum, m, maxd
    integer :: maxdr, maxmp, maxpdr, maxq, minacc, nacccor, naccd1, naccd2, naccleg, nacclega
    integer :: nacclegb, nacclest, naccnum, naccr1, naccrpl, nacct1, nacct2, nacct3, nacct4, ndec
    integer :: nex, nmterm, npds, nps, nqds, nqnds, nqns, nqs, nratio, nsdneg
    integer :: nsdrho, nsdrhor1, nspdsum, nspdsumi, nspdsumr, nspsum, nspsumi, nspsumr, nsqdsum, nsqdsumi
    integer :: nsqdsumr, nsqndsum, nsqndsumi, nsqndsumr, nsqnsum, nsqnsumi, nsqnsumr, nsqsum, nsqsumi, nsqsumr
    integer :: nstest, nsubdleg, nsubleg, ntestdm, ntestm, numc1, numc2, numc3, numc4
#ifdef SWF_PRECISION_MPFR
    SW_REAL :: rm
#else
    ! Preserve the native default-real temporaries used by the original recurrence.
    real(kind=kind(1.0)) :: rm
#endif
!
!  real(knd) scalars and arrays
        SW_REAL dconp, dconq, dconqn, dec, pdsumpi, pdsumpr, psumpi, psumpr, &
                  qdm1, qm1, qndsumpi, qndsumpr, qnsumpi, qnsumpr, qsumpi, &
                  qsumpr, qdsumpi, qdsumpr, spdsumpi, spdsumpr, spsumpi, &
                  spsumpr, ten, termpq, test, testd, testm, testdm, testp, tm, x
        SW_REAL prx(maxpdr), pdrx(maxpdr), qdl(lnum), qdr(maxq), &
                  qdqr(maxmp), ql(lnum), qr(maxq)
!
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, dfnorm, dmfnorm, dneg, dnegjf, dnew, dnewd, dold, &
                     doldd, dc01, psum, pdsum, qndsum, qdsum, qnsum, &
                     qsum, r1c, r1dc, r2c, r2dc, spsum, spdsum, wronc, &
                     wronca, wroncb, wront, xden, xcoef, xrhs
        SW_COMPLEX anumt1, anumt2, anumt3, anumt4, dent1, dent2
        SW_COMPLEX drhor(maxdr), enr(maxd), enrneg(maxmp), fajo(lnum + 1)

!
!  integer arrays
        integer ifajo(lnum + 1), iqdl(lnum), iql(lnum)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        dec = ten ** (-ndec - 1)
        dconp = dec
        testp = ten ** (nex - 10)
        lm2 = (l - m) / 2
        ix = l - m - 2 * lm2
        imxp = m + m + ix
        ixx = 1 - ix
        lim1 = limleg / 2 - ix
        lim2 = limdr - 1
        wront = SW_LITERAL(1.0e0_knd,"1.0e0") / (cc * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")))
        if(ioppsum == 0) lim2 = 0
        rm = m
        tm = rm + rm
        dconq = dec
        dconqn = dec
        dnegjf = dneg * dc01
        if(m == 0) dnegjf = dc01
        iterm = int(log10(abs(dnegjf)))
        dnegjf = dnegjf * ten ** (-iterm)
        idnegjf = idneg + idc01 + iterm
        if(m == 0) idnegjf = idc01 + iterm
        fajo(l - m + 1) = fajo(l - m + 1) * dmfnorm * dnegjf / dfnorm
        iterm = int(log10(abs(fajo(l - m + 1))))
        fajo(l - m + 1) = fajo(l - m + 1) * ten ** (-iterm)
        ifajo(l - m + 1) = ifajo(l - m + 1) + idnegjf + iterm + idmfe - idfe
!
!  begin calculation of series for r2
!
!  calculate d*q sum over positive n using pyramid summation
!
!  backward summation
        qsum = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        qdsum = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        qsumpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        qsumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        qdsumpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        qdsumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(lm2 == 0) go to 20
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        j = lm2
          do 10 jj = 1, lm2
          dnew = -dold / (qr(j + j + imxp) * qr(j + j + imxp - 1) * enr(j))
          qsum = qsum + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) qsumpr = qsumpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) qsumpi = qsumpi + aimag(dnew)
          dnewd = -doldd / (qdr(j + j + imxp) * qdr(j + j + imxp - 1) * enr(j))
          qdsum = qdsum + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) qdsumpr = qdsumpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) qdsumpi = qdsumpi+ &
                                                     aimag(dnewd)
            if(abs(qsum) > testp .or. abs(qdsum) > testp) then
            r2c = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
            r2dc = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
            ir2e = nex
            ir2de = nex
            nsubleg = ndec
            nsubdleg = ndec
            jleg = j
            jlegp = 0
            jnleg = 0
            kflagl = 1
            go to 180
            end if
          if((abs(dnew / qsum) + abs(dnewd / qdsum)) < dconq) go to 20
          dold = dnew
          doldd = dnewd
          j = j - 1
10        continue
20      continue
!
!  forward summation
        jlow = lm2 + 1
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 30 j = jlow, lim1
          dnew = -dold * enr(j) * qr(j + j + imxp) * qr(j + j + imxp - 1)
          qsum = qsum + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) qsumpr = qsumpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) qsumpi = qsumpi + aimag(dnew)
          dnewd = -doldd * enr(j) * qdr(j + j + imxp) * qdr(j + j + imxp - 1)
          qdsum = qdsum + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) qdsumpr = qdsumpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) qdsumpi = qdsumpi + aimag(dnewd)
          if((abs(dnew / qsum) + abs(dnewd / qdsum)) < dconq) go to 40
          dold = dnew
          doldd = dnewd
30        continue
40      continue
        jleg = j
        if(jleg > lim1) jleg = lim1
        nsqsumr = 0
        if(SW_CONVERT_REAL(qsum) * qsumpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqsumr = int(log10(abs(qsumpr &
                                                  /SW_CONVERT_REAL(qsum))))
        if(nsqsumr > ndec) nsqsumr = ndec
        if(nsqsumr < 0) nsqsumr = 0
        nsqsumi = 0
        if(aimag(qsum) * qsumpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqsumi= &
                                    int(log10(abs(qsumpi / aimag(qsum))))
        if(nsqsumi > ndec) nsqsumi = ndec
        if(nsqsumi < 0) nsqsumi = 0
        nsqsum = nsqsumr
          if(aimag(qsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(qsum) / SW_CONVERT_REAL(qsum))))
          if(iterm < 0) nsqsum = max(nsqsumr, nsqsumi + iterm)
          if(iterm > 0) nsqsum = max(nsqsumi, nsqsumr - iterm)
          end if
        nsqdsumr = 0
        if(SW_CONVERT_REAL(qdsum) * qdsumpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqdsumr = int(log10(abs &
                                                 (qdsumpr / SW_CONVERT_REAL(qdsum))))
        if(nsqdsumr > ndec) nsqdsumr = ndec
        if(nsqdsumr < 0) nsqdsumr = 0
        nsqdsumi = 0
        if(aimag(qdsum) * qdsumpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqdsumi = int(log10(abs &
                                               (qdsumpi / aimag(qdsum))))
        if(nsqdsumi > ndec) nsqdsumi = ndec
        if(nsqdsumi < 0) nsqdsumi = 0
        nsqdsum = nsqdsumr
          if(aimag(qdsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(qdsum) / SW_CONVERT_REAL(qdsum))))
          if(iterm < 0) nsqdsum = max(nsqdsumr, nsqdsumi + iterm)
          if(iterm > 0) nsqdsum = max(nsqdsumi, nsqdsumr - iterm)
          end if
        qsum = qsum * ql(l - m + 1) / (fajo(l - m + 1) * termpq)
        iterm = 0
        if(abs(qsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(qsum)))
        qsum = qsum * (ten ** (-iterm))
        iqsum = iql(l - m + 1) - ifajo(l - m + 1) - itermpq + iterm
        qdsum = qdsum * qdl(l - m + 1) / (fajo(l - m + 1) * termpq)
        iterm = 0
        if(abs(qdsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(qdsum)))
        qdsum = qdsum * (ten ** (-iterm))
        iqdsum = iqdl(l - m + 1) - ifajo(l - m + 1) - itermpq + iterm
          if(2 * (m / 2) == m) then
          qsum = -qsum
          qdsum = -qdsum
          end if
          if(2 * ((l - m + 1) / 4) /= (l - m + 1) / 2) then
          qsum = -qsum
          qdsum = -qdsum
          end if
45      continue
!
!  calculate d*q sum over negative n
        qnsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        qndsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        qnsumpr = SW_LITERAL(0.0e0_knd,"0.0e0")
        qnsumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        qndsumpr = SW_LITERAL(0.0e0_knd,"0.0e0")
        qndsumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        iqnsum = 0
        iqndsum = 0
        j2 = 0
        nmterm = 0
        nsqnsum = 0
        nsqndsum = 0
        if(iopqnsum == 0 .or. m == 0) go to 90
        nmterm = m
        qnsum = enrneg(m)
        qndsum = qnsum * qdqr(m + m)
        j2 = 1
        if(ix == 1) go to 50
        qnsum = qnsum * qr(m + m - 1)
        qndsum = qnsum * qdqr(m + m - 1)
50      continue
        if(SW_CONVERT_REAL(qnsum) > SW_LITERAL(0.0e0_knd,"0.0e0")) qnsumpr = SW_CONVERT_REAL(qnsum)
        if(aimag(qnsum) > SW_LITERAL(0.0e0_knd,"0.0e0")) qnsumpi = aimag(qnsum)
        if(SW_CONVERT_REAL(qndsum) > SW_LITERAL(0.0e0_knd,"0.0e0")) qndsumpr = SW_CONVERT_REAL(qndsum)
        if(aimag(qndsum) > SW_LITERAL(0.0e0_knd,"0.0e0")) qndsumpi = aimag(qndsum)
          if(m == 1) then
          jnleg = 1
          go to 80
          end if
        dold = qnsum
          do 60 j = 2, m
          dnew = -dold * enrneg(m - j + 1) * qr(imxp - j - j + 1) * qr(imxp - j - j + 2)
          qnsum = qnsum + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) qnsumpr = qnsumpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) qnsumpi = qnsumpi + aimag(dnew)
          dnewd = dnew * qdqr(imxp - j - j + 1)
          qndsum = qndsum + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) qndsumpr = qndsumpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) qndsumpi = qndsumpi + aimag(dnewd)
          if(abs(dnew / qnsum) + abs(dnewd / qndsum) < dec) go to 70
          dold = dnew
60        continue
70      jnleg = j
        if(jnleg > m) jnleg = m
80      nsqnsumr = 0
        if(SW_CONVERT_REAL(qnsum) * qnsumpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqnsumr = int(log10(abs &
                                              (qnsumpr / SW_CONVERT_REAL(qnsum))))
        if(nsqnsumr > ndec) nsqnsumr = ndec
        if(nsqnsumr < 0) nsqnsumr = 0
        nsqnsumi = 0
        if(aimag(qnsum) * qnsumpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqnsumi = int(log10(abs &
                                              (qnsumpi / aimag(qnsum))))
        if(nsqnsumi > ndec) nsqnsumi = ndec
        if(nsqnsumi < 0) nsqnsumi = 0
        nsqnsum = nsqnsumr
          if(aimag(qnsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(qnsum) / SW_CONVERT_REAL(qnsum))))
          if(iterm < 0) nsqnsum = max(nsqnsumr, nsqnsumi + iterm)
          if(iterm > 0) nsqnsum = max(nsqnsumi, nsqnsumr - iterm)
          end if
        nsqnsum = max(nsqnsum, nsdneg)
        nsqndsumr = 0
        if(SW_CONVERT_REAL(qndsum) * qndsumpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqndsumr = int(log10(abs &
                                               (qndsumpr / SW_CONVERT_REAL(qndsum))))
        if(nsqndsumr > ndec) nsqndsumr = ndec
        if(nsqndsumr < 0) nsqndsumr = 0
        nsqndsumi = 0
        if(aimag(qndsum) * qndsumpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) nsqndsumi = int(log10(abs &
                                              (qndsumpi / aimag(qndsum))))
        if(nsqndsumi > ndec) nsqndsumi = ndec
        if(nsqndsumi < 0) nsqndsumi = 0
        nsqndsum = nsqndsumr
          if(aimag(qndsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(qndsum) / SW_CONVERT_REAL(qndsum))))
          if(iterm < 0) nsqndsum = max(nsqndsumr, nsqndsumi + iterm)
          if(iterm > 0) nsqndsum = max(nsqndsumi, nsqndsumr - iterm)
          end if
        nsqndsum = max(nsqndsum, nsdneg)
        qnsum = qnsum * qm1 * dc01 / (fajo(l - m + 1) * termpq)
        iterm = int(log10(abs(qnsum)))
        qnsum = qnsum * (ten ** (-iterm))
        iqnsum = iqm1 + idc01 - ifajo(l - m + 1) - itermpq + iterm
          if(iqnsum - iqsum < -ndec) then
          qnsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          else
          qnsum = qnsum * (ten ** (iqnsum - iqsum))
          end if
        qndsum = qndsum * qm1 * dc01 / (fajo(l - m + 1) * termpq)
        iterm = int(log10(abs(qndsum)))
        qndsum = qndsum * (ten ** (-iterm))
        iqndsum = iqm1 + idc01 - ifajo(l - m + 1) - itermpq + iterm
          if(iqndsum - iqdsum < -ndec) then
          qndsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          else
          qndsum = qndsum * (ten ** (iqndsum - iqdsum))
          end if
          if(2 * (m / 2) /= m) then
          qnsum = -qnsum
          qndsum = -qndsum
          end if
90      continue
!
!       calculate d(rho|n)*p summation
        psum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        pdsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        ipsum = 0
        ipdsum = 0
        jlegp = 0
        nspsumr = 0
        nspsumi = 0
        nspdsumr = 0
        nspdsumi = 0
        nspsum = 0
        nspdsum = 0
        if(ioppsum == 0) go to 160
        psum = prx(ixx + 1) * drhor(1)
        pdsum = pdrx(ixx + 1) * drhor(1)
        dold = psum
        doldd = pdsum
        if(m /= 0 .or. ix /= 1) go to 100
        pdsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = drhor(1)
100     continue
        spsum = psum
        spdsum = pdsum
        psumpr = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(SW_CONVERT_REAL(psum) > SW_LITERAL(0.0e0_knd,"0.0e0")) psumpr = SW_CONVERT_REAL(psum)
        psumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(aimag(psum) > SW_LITERAL(0.0e0_knd,"0.0e0")) psumpi = aimag(psum)
        pdsumpr = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(SW_CONVERT_REAL(pdsum) > SW_LITERAL(0.0e0_knd,"0.0e0")) pdsumpr = SW_CONVERT_REAL(pdsum)
        pdsumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(aimag(pdsum) > SW_LITERAL(0.0e0_knd,"0.0e0")) pdsumpi = aimag(pdsum)
        spsumpr = psumpr
        spsumpi = psumpi
        spdsumpr = pdsumpr
        spdsumpi = pdsumpi
        testm = SW_LITERAL(1.0e0_knd,"1.0e0")
        testdm = SW_LITERAL(1.0e0_knd,"1.0e0")
        iflagp = 0
        jlegpf = 1
        jlegpd = 1
          do 130 j = 2, lim2
          dnew = dold * drhor(j) * prx(j + j - ix)
          psum = psum + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) psumpr = psumpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) psumpi = psumpi + aimag(dnew)
          dnewd = doldd * drhor(j) * pdrx(j + j - ix)
          pdsum = pdsum + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) pdsumpr = pdsumpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) pdsumpi = pdsumpi + aimag(dnewd)
            if(abs(psum) > testp .or. abs(pdsum) > testp) then
            r2c = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
            r2dc = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
            ir2e = nex
            ir2de = nex
            nsubleg = ndec
            nsubdleg = ndec
            jlegp = j
            jnleg = 0
            kflagl = 1
            go to 180
            end if
          test = abs(dnew / psum)
          testd = abs(dnewd / pdsum)
          if(test > testm .or. test == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 110
          testm = test
          spsum = psum
          spsumpr = psumpr
          spsumpi = psumpi
          jlegpf = j
110    if(testd > testdm .or. testd == SW_LITERAL(0.0e0_knd,"0.0e0")) go to 120
          testdm = testd
          spdsum = pdsum
          spdsumpr = pdsumpr
          spdsumpi = pdsumpi
          jlegpd = j
120    if(test + testd < dconp) go to 140
          dold = dnew
          doldd = dnewd
130       continue
        go to 150
140     continue
        iflagp = 1
150     jlegp = j
        if(jlegp > lim2) jlegp = lim2
        jlegp = max(jlegpf, jlegpd)
        psum = spsum
        pdsum = spdsum
        psumpr = spsumpr
        psumpi = spsumpi
        pdsumpr = spdsumpr
        pdsumpi = spdsumpi
        ntestm = -int(log10(testm + dec))
        ntestdm = -int(log10(testdm + dec))
        if(ntestm > ndec) ntestm = ndec
        if(ntestdm > ndec) ntestdm = ndec
        nspsumr = 0
        if(SW_CONVERT_REAL(psum) * psumpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) nspsumr = int(log10(abs(psumpr &
                                                  /SW_CONVERT_REAL(psum))))
        if(nspsumr > ndec) nspsumr = ndec
        if(nspsumr < 0) nspsumr = 0
        nspsumi = 0
        if(aimag(psum) * psumpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) nspsumi= &
                                 int(log10(abs(psumpi / aimag(psum))))
        if(nspsumi > ndec) nspsumi = ndec
        if(nspsumi < 0) nspsumi = 0
        nspsum = nspsumr
          if(aimag(psum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(psum) / SW_CONVERT_REAL(psum))))
          if(iterm < 0) nspsum = max(nspsumr, nspsumi + iterm)
          if(iterm > 0) nspsum = max(nspsumi, nspsumr - iterm)
          end if
        nspsum = max(nspsum, nsdrhor1 - nsdrho, ndec - ntestm)
        nspdsumr = 0
        if(SW_CONVERT_REAL(pdsum) * pdsumpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) nspdsumr = int(log10(abs &
                                                 (pdsumpr / SW_CONVERT_REAL(pdsum))))
        if(nspdsumr > ndec) nspdsumr = ndec
        if(nspdsumr < 0) nspdsumr = 0
        nspdsumi = 0
        if(aimag(pdsum) * pdsumpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) nspdsumi = int(log10(abs &
                                               (pdsumpi / aimag(pdsum))))
        if(nspdsumi > ndec) nspdsumi = ndec
        if(nspdsumi < 0) nspdsumi = 0
        nspdsum = nspdsumr
          if(aimag(pdsum) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          iterm = int(log10(abs(aimag(pdsum) / SW_CONVERT_REAL(pdsum))))
          if(iterm < 0) nspdsum = max(nspdsumr, nspdsumi + iterm)
          if(iterm > 0) nspdsum = max(nspdsumi, nspdsumr - iterm)
          end if
        nspdsum = max(nspdsum, nsdrho - nsdrhor1, ndec - ntestdm)
        psum = -psum * dnegjf * termpq / fajo(l - m + 1)
        iterm = 0
        if(psum /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(psum)))
        psum = psum * (ten ** (-iterm))
        ipsum = idnegjf + itermpq - ifajo(l - m + 1) + iterm
          if(ipsum - iqsum < -ndec) then
          psum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          else
          psum = psum * (ten ** (ipsum - iqsum))
          end if
        pdsum = pdsum * dnegjf * termpq / fajo(l - m + 1)
        if(m /= 0) pdsum = -pdsum * rm * x / (x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))
        iterm = 0
        if(pdsum /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(pdsum)))
        pdsum = pdsum * (ten ** (-iterm))
        ipdsum = idnegjf + itermpq - ifajo(l - m + 1) + iterm
          if(ipdsum - iqdsum < -ndec) then
          pdsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          else
          pdsum = pdsum * (ten ** (ipdsum - iqdsum))
          end if
        if(2 * ((l - m) / 2) == (l - m)) pdsum = -pdsum
160     continue
        r2c = qsum + qnsum + psum
        r2dc = qdsum + qndsum + pdsum
        wronca = r1c * r2dc * (ten ** (ir1e + iqdsum))
        wroncb = r1dc * r2c * (ten ** (ir1de + iqsum))
        wronc = wronca - wroncb
        naccleg = -int(log10(abs((wronc - wront) / wront) + dec))
        if(naccleg < 0) naccleg = 0
        if(naccleg > ndec - 1) naccleg = ndec - 1
        nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
        if(nacccor < 0) nacccor = 0
        if(nacccor > naccrpl) nacccor = naccrpl
        nacclega = naccleg
        if(naccleg > 0) naccleg = min(naccleg + nacccor, ndec - jsub, naccr1)
        nacclegb = naccleg
        nstest = max(nspsum, nspdsum)
        iflag2 = 0
        if(nsdrhor1 /= 0 .and. naccleg < minacc .and. nacclega > 1 &
            .and. x <= SW_LITERAL(0.01e0_knd,"0.01e0")) iflag2 = 1
          if(iflag2 == 1) then
          anumt1 = qdsum * r1c * ten ** (ir1e + iqdsum)
          anumt2 = qndsum * r1c * ten ** (ir1e + iqdsum)
          anumt3 = qsum * r1dc * ten ** (ir1de + iqsum)
          anumt4 = qnsum * r1dc * ten ** (ir1de + iqsum)
          numc1 = -ndec
          if(abs(anumt1) /= SW_LITERAL(0.0e0_knd,"0.0e0")) numc1 = int(log10(abs(anumt1 / wront)))
          numc2 = -ndec
          if(abs(anumt2) /= SW_LITERAL(0.0e0_knd,"0.0e0")) numc2 = int(log10(abs(anumt2 / wront)))
          numc3 = -ndec
          if(abs(anumt3) /= SW_LITERAL(0.0e0_knd,"0.0e0")) numc3 = int(log10(abs(anumt3 / wront)))
          numc4 = -ndec
          if(abs(anumt4) /= SW_LITERAL(0.0e0_knd,"0.0e0")) numc4 = int(log10(abs(anumt4 / wront)))
          nacct1 = ndec - (max(ifsub, nsqdsum) + numc1)
          if(nacct1 > ndec) nacct1 = ndec
          nacct2 = ndec - (max(ifsub, nsqndsum) + numc2)
          if(nacct2 > ndec) nacct2 = ndec
          nacct3 = ndec - (max(ifsub, nsqsum) + numc3)
          if(nacct3 > ndec) nacct3 = ndec
          nacct4 = ndec - (max(ifsub, nsqnsum) + numc4)
          if(nacct4 > ndec) nacct4 = ndec
          naccnum = min(nacct1, nacct2, nacct3, nacct4)
          if(naccnum < 0) naccnum = 0
          dent1 = r1c * pdsum * ten ** (ir1e + iqdsum)
          dent2 = r1dc * psum * ten ** (ir1de + iqsum)
          nratio = 0
          if(abs(dent1 * dent2) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
              nratio = int(log10(abs(dent1 / dent2)))
            if(nratio > 0) then
            naccd1 = ndec - nspdsum
            naccd2 = ndec - nspsum + nratio
            else
            naccd2 = ndec - nspsum
            naccd1 = ndec - nspdsum - nratio
            end if
          nacclest = min(naccnum, naccd1, naccd2, naccr1, itestm - 2, ndec - nacccor)
          if(nacclest < 0) nacclest = 0
            if(nacclest > naccleg) then
            xrhs = wront - (qdsum + qndsum) * r1c * ten ** (ir1e + iqdsum)+ &
                    (qsum + qnsum) * r1dc * ten ** (ir1de + iqsum)
            xden = (r1c * pdsum * ten ** (ir1e + iqdsum) - r1dc * psum* &
                    ten ** (ir1de + iqsum))
            xcoef = xrhs / xden
            psum = psum * xcoef
            pdsum = pdsum * xcoef
            r2c = qsum + qnsum + psum
            r2dc = qdsum + qndsum + pdsum
            jflagl = 1
            naccleg = nacclest
            end if
          end if
        nqs = 0
        if(qsum / r2c == SW_LITERAL(0.0e0_knd,"0.0e0")) nqs = -ndec
        if(qsum / r2c /= SW_LITERAL(0.0e0_knd,"0.0e0")) nqs = int(log10(abs(qsum / r2c)))
        nqns = 0
        if(qnsum / r2c == SW_LITERAL(0.0e0_knd,"0.0e0")) nqns = -ndec
        if(m /= 0 .and. iopqnsum /= 0 .and. qnsum / r2c /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
                      nqns = int(log10(abs(qnsum / r2c)))
        nps = 0
        if(psum / r2c == SW_LITERAL(0.0e0_knd,"0.0e0")) nps = -ndec
        if(ioppsum /= 0 .and. psum / r2c /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
                      nps = int(log10(abs(psum / r2c)))
        nsqsum = max(nsqsum, nsdneg) + nqs
        if(nsqsum < 0) nsqsum = 0
        if(nsqsum > ndec) nsqsum = ndec
        if(jflagl == 0) nspsum = max(nspsum, nsdrho) + nps
        if(jflagl == 1) nspsum = max(nspsum, nsdrho - nsdrhor1) + nps
        if(nspsum < 0) nspsum = 0
        if(nspsum > ndec) nspsum = ndec
        nsqnsum = max(nsqnsum, nsdneg) + nqns
        if(nsqnsum < 0) nsqnsum = 0
        if(nsqnsum > ndec) nsqnsum = ndec
        nsubleg = max(nsqsum, nsqnsum, nspsum, jsub)
        r2dc = qdsum + qndsum + pdsum
        nqds = 0
        if(qdsum / r2dc == SW_LITERAL(0.0e0_knd,"0.0e0")) nqds = -ndec
        if(qdsum / r2dc /= SW_LITERAL(0.0e0_knd,"0.0e0")) nqds = int(log10(abs(qdsum / r2dc)))
        nqnds = 0
        if(qndsum / r2dc == SW_LITERAL(0.0e0_knd,"0.0e0")) nqnds = -ndec
        if(m /= 0 .and. iopqnsum /= 0 .and. qndsum / r2dc /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
                      nqnds = int(log10(abs(qndsum / r2dc)))
        if(qnsum / r2c == SW_LITERAL(0.0e0_knd,"0.0e0") .and. qndsum / r2dc == SW_LITERAL(0.0e0_knd,"0.0e0")) &
           iopqnsum = 0
        npds = 0
        if(pdsum / r2c == SW_LITERAL(0.0e0_knd,"0.0e0")) npds = -ndec
        if(ioppsum /= 0 .and. pdsum / r2dc /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
                      npds = int(log10(abs(pdsum / r2dc)))
        if(psum / r2c == SW_LITERAL(0.0e0_knd,"0.0e0") .and. pdsum / r2dc == SW_LITERAL(0.0e0_knd,"0.0e0")) ioppsum = 0
        nsqdsum = max(nsqdsum, nsdneg) + nqds
        if(nsqdsum < 0) nsqdsum = 0
        if(nsqdsum > ndec) nsqdsum = ndec
        if(jflagl == 0) nspdsum = max(nspdsum, nsdrho) + npds
        if(jflagl == 1) nspdsum = max(nspdsum, nsdrho - nsdrhor1) + npds
        if(nspdsum < 0) nspdsum = 0
        if(nspdsum > ndec) nspdsum = ndec
        nsqndsum = max(nsqndsum, nsdneg) + nqnds
        if(nsqndsum < 0) nsqndsum = 0
        if(nsqndsum > ndec) nsqndsum = ndec
        nsubdleg = max(nsqdsum, nsqndsum, nspdsum, jsub)
        naccleg = min(naccleg, ndec - max(nsubleg, nsubdleg))
        if(naccleg < 0) naccleg = 0
        if(jflag == 1) naccleg = min(naccleg, ndec - max(nsqsum, nsqnsum, &
                      nsqdsum, nsqndsum))
        if(ioppsum /= 0 .and. naccleg > 2 .and. nps < (-ndec - ndec) .and. &
            npds < (-ndec - ndec)) ioppsum = 0
        if(iopqnsum /= 0 .and. naccleg /= 0 .and. nqns < (-ndec - ndec) .and. &
            nqnds < (-ndec - ndec)) iopqnsum = 0
        iterm = int(log10(abs(r2c)))
        r2c = r2c * (ten ** (-iterm))
        ir2e = iqsum + iterm
        if(abs(r2c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 170
        r2c = r2c * ten
        ir2e = ir2e - 1
170     continue
        iterm = int(log10(abs(r2dc)))
        r2dc = r2dc * (ten ** (-iterm))
        ir2de = iqdsum + iterm
        if(abs(r2dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 180
        r2dc = r2dc * ten
        ir2de = ir2de - 1
180     continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(ioppsum == 1 .and. iopqnsum == 1) write(40, 190) jleg, jlegp, &
                                  jnleg, lim1, lim2, m, nsubleg, nsubdleg
#endif
#ifndef SWF_PRECISION_MPFR
190     format(8x,'r2leg: qsum, psum and qnsum series converged in ',i6, &
              ',' i6,' and ',i4,' terms; ',i6,',' i6,' and ' i4, &
              ' terms avail.',/,15x, i2,' and ',i2,' digits of sub.', &
              ' error in r2 and r2d.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioppsum == 1 .and. iopqnsum == 0) write(40, 200) jleg, jlegp, &
                                           lim1, lim2, nsubleg, nsubdleg
#endif
#ifndef SWF_PRECISION_MPFR
200     format(8x,'r2leg: qsum and psum series converged in ',i6, &
              ' and ',i6,' terms; ',i6,' and ',i6,' terms avail.',/, &
              15x, i2,' and ',i2,' digits of sub. error in r2 and r2d;', &
              ' qnsum is negligible.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioppsum == 0 .and. iopqnsum == 1) write(40, 210) jleg, jnleg, &
                                           lim1, m, nsubleg, nsubdleg
#endif
#ifndef SWF_PRECISION_MPFR
210     format(8x,'r2leg: qsum and qnsum series converged in ',i6, &
              ' and ',i4,' terms; ',i6,' and ',i4,' terms avail.',/, &
               15x, i2,' and ',i2,' digits of sub. error in r2 and r2d;' &
               ' psum is negligible.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioppsum == 0 .and. iopqnsum == 0) write(40, 220) jleg, lim1, &
                                                  nsubleg, nsubdleg
#endif
#ifndef SWF_PRECISION_MPFR
220     format(8x,'r2leg: qsum series converged in ',i6,' terms with ', &
               i6,' terms avail.; 'i2,' and ',i2,' digits of',/,15x, &
               'sub. error in r2 and r2d; psum and qnsum are ', &
               'negligible.')
#endif
#ifndef SWF_PRECISION_MPFR
        if(jflagl == 1) write(40, 230)
#endif
#ifndef SWF_PRECISION_MPFR
230     format(15x,'Wronskian used to improve accuracy of the', &
                ' the leading psum coefficient drhor(1).')
#endif
end if
        return
        end subroutine
!
!
        subroutine r2leg1(l, m, cc, x, limq, maxq, ndec, eigval, qr, qdr, &
                          qm0, qdm0, r1c, ir1e, r2c, ir2e, r2dc, ir2de, jleg1)
!
!  purpose:     To evaluate the oblate radial function of the
!               second kind and its first derivative with respect
!               to x using an expansion in associated Legendre
!               functions of the second kind. This expansion is
!               due to Baber and Hasse.
!
!  parameters:
!
!     input :   l       : l
!               m       : m
!               cc      : complex c
!               x       : radial coordinate x
!               limq    : the maximum number of terms available
!               maxq    : dimension of qr,qdr,aratio,coef1,
!                         coef2,coef3
!               ndec    : number of decimal digits available in real
!                         arithemetic
!               eigval  : eigenvalue
!               qr      : array of ratios of successive associated
!                         Legendre functions of the second kind
!                                                 m    m
!                         beginning with qr(1) = Q  / Q . Note that
!                                                 1    0
!                         this differs from the choice used in r2leg
!                         where functions with negative degree are
!                         also used and where ratios involving degrees
!                         less than m are inverted.
!               qdr     : ratios of first derivatives of successive
!                         Legendre functions of the second kind
!                                                   m     m
!                         beginning with qdr(1) = Q'  / Q' . Note that
!                                                   1     0
!                         this differs from the choice used in r2leg
!                         where functions with negative degree are
!                         also used and where ratios involving a degree
!                         less than m are inverted.
!               qm0     : associated Legendre function of the second
!                         kind with order m and degree 0.
!               qdm0    : first derivative of the associated Legendre
!                         function of the second kind with order m and
!                         degree 0.
!               r1c     : charcteristic of the corresponding radial
!                         function of the first kind
!               ir1e    : exponent of the corresponding radial function
!                         of the first kind
!
!     output:   r2c     : characteristic of oblate
!                         radial function of the second kind
!               ir2e    : exponent of oblate radial function of the
!                         second kind
!               r2dc    : characteristic of derivative with
!                         respect to x of the oblate radial function
!                         of the second kind
!               ir2de   : exponent of derivative with respect to x of
!                         the oblate radial function of second kind
!               jleg1   : number of terms taken in the series
!
    integer :: ir1e, ir2de, ir2e, j, jleg1, l, la, limq, m, m2
    integer :: maxq, n, ndec
!
!  real(knd) scalars and arrays
        SW_REAL dec, em, qm0, qdm0, ten, term, x, xx, qr(maxq), qdr(maxq)
!
!  complex(knd) scalars
        SW_COMPLEX arg, cc, eigval, ea, e3, ra, r1c, r1, r2, r2c, r2d, r2dc, r3, &
                     sumi, sumdi, sumr, sumdr, termi, termdi, termr, termdr
!  complex(knd) arays
        SW_COMPLEX aratio(maxq), coef1(maxq), coef2(maxq), coef3(maxq)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        em = m
        m2 = m + m
        dec = ten ** (-ndec - 1)
        arg = cc * x
        xx = x * x + SW_LITERAL(1.0e0_knd,"1.0e0")
        r1 = r1c * (ten ** (ir1e))
        ea = sin(arg) / cc
        ra = cos(arg) / cc
          if(m /= 0) then
          ea = ea / em
          ra = ra / em
          end if
        la = l - (l / 4) * 4 + 1
          if(la == 1) then
          r3 = ra
          e3 = -ea
          end if
          if(la == 2) then
          e3 = ra
          r3 = ea
          end if
          if(la == 3) then
          r3 = -ra
          e3 = ea
          end if
          if(la == 4) then
          e3 = -ra
          r3 = -ea
          end if
        m2 = m + m
          do 10 j = 1, limq
          n = j - m - 1
          coef1(j) = cc * 2 * (n + m + 1) * (n + m2 + 1) / (n + n + m2 + 3)
          term = (n + m) * (n + m + 1)
          coef2(j) = term - eigval - cc * cc
          coef3(j) = cc * (n + n) * (n + m) / (n + n + m2 - 1)
10        continue
        aratio(1) = coef2(1) / coef1(1)
        aratio(limq) = SW_LITERAL(0.0e0_knd,"0.0e0")
          do 20 j = limq - 1, m + 2,-1
          aratio(j - 1) = coef3(j) / (coef1(j) * aratio(j) - coef2(j))
          if(abs(aratio(j - 1)) > SW_LITERAL(1.0e0_knd,"1.0e0")) go to 30
20        continue
30      continue
          do 40 n = 2, j - 1
          aratio(n) = (coef2(n) + coef3(n) / aratio(n - 1)) / coef1(n)
40        continue
        sumi = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumdi = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        termi = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        termdi = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumr = aratio(1) * qr(1)
        sumdr = aratio(1) * qdr(1)
        termr = sumr
        termdr = sumdr
          do 50 j = 2, limq - 2, 2
          termi = -termi * aratio(j - 1) * aratio(j) * qr(j - 1) * qr(j)
          termdi = -termdi * aratio(j - 1) * aratio(j) * qdr(j - 1) * qdr(j)
          termr = -termr * aratio(j) * aratio(j + 1) * qr(j) * qr(j + 1)
          termdr = -termdr * aratio(j) * aratio(j + 1) * qdr(j) * qdr(j + 1)
          sumi = sumi + termi
          sumdi = sumdi + termdi
          sumr = sumr + termr
          sumdr = sumdr + termdr
          if(abs(termi / sumi) + abs(termdi / sumdi) > dec) go to 50
          if(abs(termr / sumr) + abs(termdr / sumdr) > dec) go to 50
          go to 60
50        continue
60      continue
        jleg1 = min(j + 1, limq - 1)
        sumi = sumi * qm0
        sumdi = sumdi * qdm0
        sumr = sumr * qm0
        sumdr = sumdr * qdm0
        r2 = r3 * sumi + e3 * sumr
        r2d = r3 * sumdi + e3 * sumdr
          if(4 * ((m + 3) / 4) == m + 3) then
          r2d = -r2d
          end if
          if(2 * (m / 2) /= m) then
          r2 = -r2
          end if
        ir2e = int(log10(abs(r2)))
        r2c = r2 * (ten ** (-ir2e))
        if(abs(r2c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 70
        r2c = r2c * ten
        ir2e = ir2e - 1
        r2d = r2d + cc * r1
70      continue
        ir2de = int(log10(abs(r2d)))
        r2dc = r2d * (ten ** (-ir2de))
        if(abs(r2dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 80
        r2dc = r2dc * ten
        ir2de = ir2de - 1
80      continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 90) jleg1, limq
#endif
#ifndef SWF_PRECISION_MPFR
90      format(8x,'r2leg1: series converged in ',i6, &
               ' terms; ',i6,' terms avail.')
#endif
end if
        return
        end subroutine
!
!
        subroutine r2neu0 (l, m, cc, x, limneu, ndec, nex, maxd, maxlp, maxn, &
                           minacc, enr, sneuf, sneun, ineue, sneudf, &
                           sneudr, dfnorm, idfe, r1dc, ir1de, r2c, ir2e, r2dc, &
                           ir2de, jneu, jtest, nsub0)
!
!  purpose:     To calculate the oblate radial function of the
!               second kind and its first derivative with respect
!               to x, using a series expansion of spherical
!               Neumann functions with argument c*sqrt(x*x+1);
!               (eta = 0)
!
!  parameters:
!
!     input:    l      : l
!               m      : m
!               cc     : complex c
!               x      : x
!               limneu : maximum number of terms to be taken in the
!                        series summations for r2 and r2d
!               ndec   : number of decimal digits available in
!                        real arithmetic
!               nex    : maximum exponent if real arithmetic
!               maxd   : dimension of enr array
!               maxlp  : dimension of the sneun, sneudn, ineue, and
!                        ineude arrays
!               maxn   : dimension of sneuf and sneudf arrays
!               minacc : number of decimal digits of desired accuracy
!                        of the resulting radial functions
!               enr    : array of ratios of successive d coefficients
!               sneuf  : array of ratios of successive spherical Neumann
!                        functions of the same parity
!               sneun  : array of characteristics for Neumann functions
!               ineue  : array of exponents for Neumann functions
!               sneudf : array of ratios of successive first derivatives
!                        of spherical Neumann functions of same parity
!               sneudr : array of ratios of first derivatives of Neumann
!                        functions to the corresponding functions
!               dfnorm : characteristic of Flammer normalization sum of
!                        d coefficients. equal to the reciprocal of
!                        the value of the d coefficient d(n = l - m)
!                        using this normalization for the angular
!                        functions
!               idfe   : exponent associated with dfnorm
!               r1dc   : charcteristic of corresponding first derivative
!                        of the radial function of the first kind
!               ir1de  : exponent of corresponding first derivative of
!                        the radial function of the first kind
!
!     output:   r2c    : characteristic of oblate radial function
!                        of the second kind
!               ir2e   : exponent of oblate radial function of the
!                        second kind
!               r2dc   : characteristic of derivative with respect
!                        to x of oblate radial function of the second
!                        kind
!               ir2de  : exponent of derivative with respect to x of
!                        oblate radial function of the second kind
!               jneu   : index of term where best convergence is
!                        achieved for r2 or for r2d, whichever term is
!                        larger
!               jtest  : smaller of the number of digits of convergence
!                        of the forward sums for r2 and r2d
!               nsub0  : larger of the subtraction errors in the series
!                        for r2 and r2d
!
    integer :: idfe, iexp, ir1de, ir2de, ir2e, iscale, iterm, itest, ix, j
    integer :: jj, jneu, jtest, jtestdm, jtestm, l, lim, limneu, lm2, m
    integer :: maxd, maxlp, maxn, minacc, mml, naccs1, naccs1i, naccs1r, naccs2, naccs2i
    integer :: naccs2r, ndec, ndsub, nex, nfac, nsub0, nterms
!
!  real(knd) scalars
        SW_REAL con, dconb, dconf, dconi, dec, rj1, rj2, rm, r2est, sumpi, &
                  sumpr, sumdpi, sumdpr, ten, test, testd, testdm, teste, &
                  testeo, testm, txi, txr, txdi, txdr, x
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, dfnorm, dnew, dnewd, dold, doldd, r1dc, r2, r2c, r2d, &
                     r2dc, r2dstore, r2dtemp, r2temp, sr2temp, sr2dtemp, &
                     sumcoef
        SW_COMPLEX enr(maxd), sneudr(maxlp), sneun(maxn), sneuf(maxn), &
                     sneudf(maxn)
!
!  integer arrays
        integer ineue(maxn)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** (nfac)
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        iscale = 0
        rm = m
        dec = ten ** (-ndec - 1)
        dconf = ten ** (-ndec - 2)
        dconi = ten ** (ndec + 5)
        iexp = -ir1de - ineue(l + 1)
          if(iexp < nfac) then
          sumcoef = (ten ** (iexp))/ &
                  (cc * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) * r1dc * sneun(l + 1))
          r2est = abs(sumcoef * dfnorm) * ten ** (idfe)
          else
          r2est = ten ** nfac
          end if
        dconb = r2est / dconi
        con = x / sqrt(x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))
        lm2 = (l - m) / 2
!
!  ix = 0 for l-m even; ix = 1 for l-m odd
        ix = l - m - 2 * lm2
        mml = m + m - 1 + ix
        lim = limneu / 2 - ix
!
!  compute radial function of the second kind
!
!  backward series
        r2temp = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        r2dtemp = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumdpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumdpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(r2est > dconi) go to 20
        if (lm2 == 0) go to 20
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 10 j = lm2, 1,-1
          jj = j + j + ix
          rj1 = jj - ix
          rj2 = jj + mml
          dnew = dold * rj1 / (rj2 * sneuf(jj + m) * enr(j))
          dnewd = doldd * rj1 / (rj2 * sneudf(jj + m) * enr(j))
          r2temp = r2temp + dnew
          r2dtemp = r2dtemp + dnewd
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpr = sumpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpi = sumpi + aimag(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpr = sumdpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpi = sumdpi + aimag(dnewd)
          dold = dnew
          doldd = dnewd
10      continue
20      continue
!
!  forward series
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        testm = SW_LITERAL(1.0e0_knd,"1.0e0")
        testdm = SW_LITERAL(1.0e0_knd,"1.0e0")
        sr2temp = r2temp
        sr2dtemp = r2dtemp
        jneu = lim
        itest = 0
          do 70 j = lm2 + 1, lim
          jj = j + j + ix
          rj1 = jj - ix
          rj2 = jj + mml
          dnew = dold * enr(j) * sneuf(jj + m) * rj2 / rj1
          dnewd = doldd * enr(j) * sneudf(jj + m) * rj2 / rj1
          r2temp = r2temp + dnew
          r2dtemp = r2dtemp + dnewd
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpr = sumpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpi = sumpi + aimag(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpr = sumdpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpi = sumdpi + aimag(dnewd)
          test = abs(dnew / r2temp)
          testd = abs(dnewd / r2dtemp)
          if(test + testd < testm + testdm) go to 30
          go to 40
30    if(test /= SW_LITERAL(0.0e0_knd,"0.0e0")) testm = test
          if(testd /= SW_LITERAL(0.0e0_knd,"0.0e0")) testdm = testd
          sr2temp = r2temp
          txr = sumpr
          txi = sumpi
          sr2dtemp = r2dtemp
          txdr = sumdpr
          txdi = sumdpi
          jneu = j
40        continue
            if(test + testd < dconf) then
              if(itest == 1) then
              go to 90
              else
              itest = 1
              end if
            else
            itest = 0
            end if
            if(abs(r2temp) > teste) then
            r2temp = r2temp * testeo
            r2dtemp = r2dtemp * testeo
            sr2temp = sr2temp * testeo
            sr2dtemp = sr2dtemp * testeo
            sumpr = sumpr * testeo
            sumpi = sumpi * testeo
            sumdpr = sumdpr * testeo
            sumdpi = sumdpi * testeo
            txr = txr * testeo
            txi = txi * testeo
            txdr = txdr * testeo
            txdi = txdi * testeo
            dnew = dnew * testeo
            dnewd = dnewd * testeo
            iscale = iscale + nfac
            end if
          dold = dnew
          doldd = dnewd
70        continue
        r2temp = sr2temp
        r2dtemp = sr2dtemp
90      continue
        nterms = min(j, lim)
        jtestm = -int(log10(testm + dec))
        if(jtestm < 0) jtestm = 0
        if(jtestm > ndec) jtestm = ndec
        jtestdm = -int(log10(testdm + dec))
        if(jtestdm < 0) jtestdm = 0
        if(jtestdm > ndec) jtestdm = ndec
        jtest = min(jtestm, jtestdm)
        naccs1r = 0
        if(txr /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccs1r = int(log10(abs(txr / SW_CONVERT_REAL(r2temp))))
        if(naccs1r < 0) naccs1r = 0
        if(naccs1r > ndec) naccs1r = ndec
        naccs1i = 0
        if(txi /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccs1i = int(log10(abs(txi / aimag(r2temp))))
        if(naccs1i < 0) naccs1i = 0
        if(naccs1i > ndec) naccs1i = ndec
        naccs2r = 0
        if(txdr /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccs2r = int(log10(abs(txdr/ &
                                      SW_CONVERT_REAL(r2dtemp))))
        if(naccs2r < 0) naccs2r = 0
        if(naccs2r > ndec) naccs2r = ndec
        naccs2i = 0
        if(txdi /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccs2i = int(log10(abs(txdi/ &
                                      aimag(r2dtemp))))
        if(naccs2i < 0) naccs2i = 0
        if(naccs2i > ndec) naccs2i = ndec
        naccs1 = max(naccs1r, naccs1i)
        naccs2 = max(naccs2r, naccs2i)
!
!  combining results to form the radial function characteristics
!  r2c and r2dc and corresponding exponents ir2e and ir2de
        r2 = r2temp * sneun(l + 1) / dfnorm
        if(ix == 1) r2 = r2 * con
        iterm = int(log10(abs(r2)))
        ir2e = ineue(l + 1) - idfe + iterm + iscale
        r2c = r2 * ten ** (-iterm)
        if(abs(r2c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 100
        r2c = r2c * ten
        ir2e = ir2e - 1
100 continue
        r2d = r2dtemp * sneun(l + 1) * cc * con * sneudr(l + 1) / dfnorm
        r2dstore = r2d * con
        ndsub = 0
        if(ix == 1) r2d = r2dstore+r2 / (x * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")))
        if(ix == 1) ndsub = -log10(abs(r2d / r2dstore))
        if(ndsub < 0) ndsub = 0
        naccs2 = naccs2 + ndsub
        nsub0 = max(naccs1, naccs2)
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 110) nterms, lim, jtestm, naccs1, jtestdm, naccs2
#endif
#ifndef SWF_PRECISION_MPFR
110     format(8x,'r2neu0 (eta=0) : numerator converged in ',i6, &
               ' terms; ',i6,' terms available.',/,15x,'r2 converged ', &
               'to ',i3,' digits with ',i3,' digits sub. error.',/, &
               15x,'r2d converged to ',i3,' digits with ',i3,' digits ', &
               'sub. error.')
#endif

#ifndef SWF_PRECISION_MPFR
        if(ix == 1 .and. ndsub > 0) write(40, 120) ndsub
#endif
#ifndef SWF_PRECISION_MPFR
120     format(15x,'subtraction error in forming r2d = ',i2,' digits.')
#endif
end if
        iterm = int(log10(abs(r2d)))
        ir2de = ineue(l + 1) - idfe + iterm + iscale
    r2dc = r2d * ten ** (-iterm)
        if(abs(r2dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 130
        r2dc = r2dc * ten
        ir2de = ir2de - 1
130 continue
        return
        end subroutine
!
!
        subroutine r2eta (l, m, cc, x, eta, nee, limeta, ndec, maxd, maxlp, maxn, &
                          maxp, minacc, wm, enr, sneuf, sneun, ineue, &
                          sneudf, sneudr, pdratt, pratb, pratt, pcoefn, &
                          ipcoefn, pdcoefn, ipdcoefn, r1c, ir1e, r1dc, ir1de, &
                          naccr1, naccrpl, naccnmax, naccr, r2c, ir2e, r2dc, &
                          ir2de, nacceta, jeta, naccd)
!
!  purpose:     To calculate the oblate radial function of the
!               second kind and its first derivative with respect
!               to x, using an expansion of spherical Neumann
!               functions.
!
!  parameters:
!
!     input:    l       : l
!               m       : m
!               cc      : complex c
!               x       : x
!               eta     : value for eta used in calculation
!               nee     : index in the array of eta values in the main
!                         program that corresponds to the value of eta
!                         used in r2eta calculations
!               limeta  : maximum number of terms available in the sums
!                         for r2 and r2d
!               ndec    : number of decimal digits available in
!                         real arithmetic
!               maxd    : dimension of enr array
!               maxlp   : maximum  l value desired; dimension
!                         of the sneun, sneudr, and ineue arrays
!               maxn    : dimension of sneuf and sneudf arrays
!               maxp    : dimension of pdratt, pratb, and pratt arrays
!               minacc  : minimum number of accurate decimal digits
!                         that are requested
!               wm      : value of 1 - eta*eta computed in a way that
!                         avoids the subtraction error that would occur
!                         if it were computed directly when eta is near
!                         unity
!               enr     : array of ratios of successive d coefficients
!               sneuf   : array of ratios of successive spherical
!                         Neumann functions of the same parity
!               sneun   : array of characteristics for Neumann functions
!               ineue   : array of exponents corresponding to sneun
!               sneudf  : array of ratios of successive first
!                         derivatives of spherical Neumann functions of
!                         the same parity
!               sneudr  : array of ratios of first derivatives of the
!                         spherical Neumann functions to the
!                         corresponding functions
!               pdratt  : array of ratios of successive first
!                         derivatives of the associated Legendre
!                         functions of the first kind of the same parity
!                         (used in numerator series)
!               pratb   : array of ratios of successive associated
!                         Legendre functions of the first kind of the
!                         same parity (used in denominator series)
!               pratt   : array of ratios of successive associated
!                         Legendre functions of the first kind of the
!                         same parity (used in numerator series)
!               pcoefn  : characteristic of the ratio of the numerator
!                         and denominator associated Legendre functions
!                         of the first kind of order m and degree l
!               ipcoefn : exponent corresponding to pcoefn
!               pdcoefn : characteristic of the ratio of the first
!                         derivative of the associated Legendre function
!                         of the first kind in the numerator and the
!                         associated Legendre function of the first kind
!                         in the denominator, both of order m and
!                         degree l
!               ipdcoefn: exponent corresponding to pdcoefn
!               r1c     : characteristic of the radial function of the
!                         first kind (calculated in r1bes)
!               irie    : exponent corresponding to r1c
!               r1dc    : characteristic of the first derivative with
!                         respect to x of the radial function of the
!                         first kind (calculated in r1bes)
!               ir1de   : exponent corresponding to r1dc
!               naccr1  : estimated accuracy of r1 and r1d
!               naccrpl : degree in decimal digits to which r2 = ir1
!                         and r2d = ir1d
!               naccnmax: maximum accuracy (in decimal digits) obtained
!                         for the current value of l from previous
!                         r2eta calculations
!               naccr   : accuracy of radial functions calculated for
!                         this value of l earlier using other methods.
!                         if this is the only method used, naccr is
!                         given either by the default value of -1 or
!                         the estimate based on the number of matching
!                         digits of paired eigenvalues
!
!     output:   r2c     : characteristic of the oblate radial function
!                         of the second kind
!               ir2e    : exponent of the oblate radial function of the
!                         second kind
!               r2dc    : characteristic of the first derivative with
!                         respect to x of the oblate radial function
!                         of the second kind
!               ir2de   : exponent corresponding to r2dc
!               nacceta : estimated number of accurate decimal digits in
!                         r2 and r2d, computed from the Wronskian
!               jeta    : maximum number of terms taken in the numerator
!                         sums for r2 and r2d
!               naccd:    estimated accuracy of the denominator series
!
!     input/
!     output:   naccnmax: maximum accuracy (in decimal digits) obtained
!                         for the current value of l from all previous
!                         r2eta calculations (input) and including the
!                         curent r2eta calculation (output)
!
    integer :: ipcoefn, ipdcoefn, ir1de, ir1e, ir2de, ir2e, iterm, ix, j, jden
    integer :: jds, jeta, jj, jmax, js, jtestdm, jtestm, l, lim, limb
    integer :: limeta, lm2, m, maxd, maxlp, maxn, maxp, minacc, nacccor, naccd
    integer :: nacceta, naccetaw, naccn, naccn1, naccn2, naccnmax, naccnmaxp, naccns1, naccns1i, naccns1r
    integer :: naccns2, naccns2i, naccns2r, naccr, naccr1, naccrpl, ndec, nee, numsub, numsubi
    integer :: numsubr
#ifdef SWF_PRECISION_MPFR
    SW_REAL :: dnewdsum, dnewsum, doldd
#else
    ! Preserve the native default-real temporaries used by the original recurrence.
    real(kind=kind(1.0)) :: dnewdsum, dnewsum, doldd
#endif
!
!  real(knd) scalars and arrays
        SW_REAL c, dcon, dconi, dec, eta, etas, pcoefn, pdcoefn, rm, rm2, &
                  r2dcoef1, r2est, r2test, sumdnpr, sumdnpi, sumdpi, &
                  sumdpr, sumnpi, sumnpr, ten, test, testd, testdm, testm, &
                  txi, txr, txdi, txdr, wm, xet, xets, x, pratb(maxp), &
                  pratt(maxp), pdratt(maxp)
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, denom, dnew, dnewd, dnewd1, dnewd2, dold, doldd1, &
                     doldd2, reld12, r1c, r1dc, r2c, r2dc, r2dcoef2, &
                     r2dtemp, r2temp, sr2temp, sr2dtemp, sumcoef, wronc, &
                     wronca, wroncb, wront
        SW_COMPLEX enr(maxd), sneudr(maxlp), sneun(maxn), sneuf(maxn), &
                     sneudf(maxn)
!
!  integer arrays
        integer ineue(maxn)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        dec = ten ** (-ndec - 2)
        rm = m
        c = abs(cc)
        dcon = ten ** (-ndec)
        dconi = ten ** (ndec + 5)
        etas = eta * eta
        xet = sqrt(x * x + wm)
        xets = xet * xet
        naccrpl = ir1e+ir1de+int(log10(abs(r1c * r1dc) * c * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))))
        if(naccrpl < 0) naccrpl = 0
        if(naccrpl > ndec) naccrpl = ndec
        sumcoef = (ten ** (-ir1de - ineue(l + 1) - ipcoefn))/ &
                (cc * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0")) * r1dc * sneun(l + 1) * pcoefn)
          if(naccrpl > 1) then
          sumcoef = sumcoef * (ten ** (ir1de+ir1de)) * cc * (x * x + SW_LITERAL(1.0e0_knd,"1.0e0"))
          end if
        r2dcoef1 = eta * wm / (xets * xet)
        r2dcoef2 = cc * x / xet
        reld12 = (r2dcoef2 / r2dcoef1) * sneudr(l + 1) * (pcoefn/ &
               pdcoefn) * ten ** (ipcoefn - ipdcoefn)
        rm2 = 2 * m
        lm2 = (l - m) / 2
        limb = 4 * int(abs(xet * SW_CONVERT_REAL(cc)) + abs(xet * aimag(cc)))
!
!  ix = 0 for l-m even; ix = 1 for l-m odd
        ix = l - m - 2 * lm2
        lim = limeta / 2 - ix
!
!  compute radial function of the second kind and its first derivative
!
!  backward series for denominator
        denom = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumdpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumdpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if (lm2 < 1) go to 20
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 10 j = lm2, 1,-1
          jj = j + j + ix
          dnew = dold / (pratb(jj + 1) * enr(j))
          denom = denom + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpr = sumdpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpi = sumdpi + aimag(dnew)
          if(abs(dnew / denom) < dec) go to 20
          dold = dnew
10        continue
20      continue
!
!  forward series for denominator
        dold = SW_LITERAL(1.0e0_knd,"1.0e0")
          do 30 j = lm2 + 1, lim
          jj = j + j + ix
          dnew = dold * enr(j) * pratb(jj + 1)
          denom = denom + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpr = sumdpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdpi = sumdpi + aimag(dnew)
          if(abs(dnew / denom) < dec) go to 40
          dold = dnew
30        continue
40      continue
        jden = j
        numsubr = 0
        if(sumdpr /= SW_LITERAL(0.0e0_knd,"0.0e0")) numsubr = int(log10(abs(sumdpr/ &
                                        SW_CONVERT_REAL(denom))))
        if(numsubr < 0) numsubr = 0
        if(numsubr > ndec) numsubr = ndec
        numsubi = 0
        if(sumdpi /= SW_LITERAL(0.0e0_knd,"0.0e0")) numsubi = int(log10(abs(sumdpi/ &
                                        aimag(denom))))
        if(numsubi < 0) numsubi = 0
        if(numsubi > ndec) numsubi = ndec
        numsub = max(numsubi, numsubr)
        naccd = ndec - max(2, int(log10(abs(cc)))) - numsub
        if(naccd < 0) naccd = 0
        r2est = abs(sumcoef * denom)
        r2test = r2est * dconi
!
!  backward series for numerator
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd1 = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd2 = reld12
        r2temp = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumnpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumnpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        r2dtemp = doldd2
        sumdnpr = SW_LITERAL(0.0e0_knd,"0.0e0")
        sumdnpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(SW_CONVERT_REAL(doldd2) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpr = SW_CONVERT_REAL(doldd2)
        if(aimag(doldd2) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpi = aimag(doldd2)
        if(l /= 0) r2dtemp = r2dtemp + &
      & SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        if(l /= 0) sumdnpr = sumdnpr + SW_LITERAL(1.0e0_knd,"1.0e0")
        jj = 0
        if(lm2 < 1) go to 60
          do 50 j = lm2, 1,-1
          jj = j + j + ix
          dnew = -dold / (sneuf(jj + m) * pratt(jj + 1) * enr(j))
          dnewd1 = -doldd1 / (sneuf(jj + m) * pdratt(jj + 1) * enr(j))
          dnewd2 = -doldd2 / (sneudf(jj + m) * pratt(jj + 1) * enr(j))
          r2temp = r2temp + dnew
          dnewd = dnewd1 + dnewd2
          r2dtemp = r2dtemp + dnewd
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpr = sumnpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpi = sumnpi + aimag(dnew)
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpr = sumdnpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpi = sumdnpi + aimag(dnewd)
          if(abs(dnew / r2temp) + abs(dnewd / r2dtemp) < dec) go to 60
          dold = dnew
          doldd1 = dnewd1
          doldd2 = dnewd2
50      continue
60      continue
        if(m == 0 .and. jj == 2) r2dtemp = r2dtemp - dnewd1
!
!  forward series for numerator
        dold = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd1 = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd2 = reld12
        test = SW_LITERAL(1.0e0_knd,"1.0e0")
        testd = SW_LITERAL(1.0e0_knd,"1.0e0")
        testm = SW_LITERAL(1.0e0_knd,"1.0e0")
        testdm = SW_LITERAL(1.0e0_knd,"1.0e0")
        js = lm2
        jds = lm2
        sr2temp = r2temp
        sr2dtemp = r2dtemp
        txr = sumnpr
        txi = sumnpi
        txdr = sumdnpr
        txdi = sumdnpi
        dnewsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        dnewdsum = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        doldd = reld12
        if(l /= 0) doldd = reld12 + SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 110 j = lm2 + 1, lim - 1
          jj = j + j + ix
          dnew = -dold * enr(j) * sneuf(jj + m) * pratt(jj + 1)
          dnewd1 = -doldd1 * enr(j) * sneuf(jj + m) * pdratt(jj + 1)
          dnewd2 = -doldd2 * enr(j) * sneudf(jj + m) * pratt(jj + 1)
          r2temp = r2temp + dnew
          if(SW_CONVERT_REAL(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpr = sumnpr + SW_CONVERT_REAL(dnew)
          if(aimag(dnew) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumnpi = sumnpi + aimag(dnew)
          if(abs(dnew) /= SW_LITERAL(0.0e0_knd,"0.0e0")) test = abs(dnew / r2temp)
          if(test >= testm) go to 80
          testm = test
          sr2temp = r2temp
          js = j
          txr = sumnpr
          txi = sumnpi
80        dnewd = dnewd1 + dnewd2
          r2dtemp = r2dtemp + dnewd
          if(SW_CONVERT_REAL(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpr = sumdnpr + SW_CONVERT_REAL(dnewd)
          if(aimag(dnewd) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumdnpi = sumdnpi + aimag(dnewd)
          if(abs(dnewd) /= SW_LITERAL(0.0e0_knd,"0.0e0")) testd = abs(dnewd / r2dtemp)
          if(testd >= testdm) go to 100
          testdm = testd
          sr2dtemp = r2dtemp
          jds = j
          txdr = sumdnpr
          txdi = sumdnpi
100    if ((test + testd) < dcon .and. jj + m > limb) go to 130
          if(abs(r2temp) + abs(r2dtemp) > r2test) go to 120
          if((abs(dnew) == SW_LITERAL(0.0e0_knd,"0.0e0")) .and. (abs(dnewd) == SW_LITERAL(0.0e0_knd,"0.0e0"))) &
                  go to 120
          dold = dnew
          doldd1 = dnewd1
          doldd2 = dnewd2
110       continue
120     r2temp = sr2temp
        r2dtemp = sr2dtemp
130     jmax = j
        jeta = js
        if(jds > js) jeta = jds
        jtestm = -int(log10(abs(testm)))
        if(jtestm < 0) jtestm = 0
        if(jtestm > ndec) jtestm = ndec
        jtestdm = -int(log10(abs(testdm)))
        if(jtestdm < 0) jtestdm = 0
        if(jtestdm > ndec) jtestdm = ndec
        naccns1r = 0
        if(txr /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns1r = int(log10(abs(txr / SW_CONVERT_REAL(r2temp))))
        if(naccns1r < 0) naccns1r = 0
        if(naccns1r > ndec) naccns1r = ndec
        naccns1i = 0
        if(txi /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns1i = int(log10(abs(txi/ &
                                        aimag(r2temp))))
        if(naccns1i < 0) naccns1i = 0
        if(naccns1i > ndec) naccns1i = ndec
        naccns2r = 0
        if(txdr /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns2r = int(log10(abs(txdr/ &
                                        SW_CONVERT_REAL(r2dtemp))))
        if(naccns2r < 0) naccns2r = 0
        if(naccns2r > ndec) naccns2r = ndec
        naccns2i = 0
        if(txdi /= SW_LITERAL(0.0e0_knd,"0.0e0")) naccns2i = int(log10(abs(txdi/ &
                                       aimag(r2dtemp))))
        if(naccns2i < 0) naccns2i = 0
        if(naccns2i > ndec) naccns2i = ndec
        naccns1 = max(naccns1r, naccns1i)
        naccns2 = max(naccns2r, naccns2i)
        naccn1 = min(jtestm - 2, ndec - 2 - naccns1)
        naccn2 = min(jtestdm - 2, ndec - 2 - naccns2)
        naccn = min(naccn1, naccn2)
        if(naccn < 0) naccn = 0
        naccnmaxp = naccnmax
        if(naccn > naccnmax) naccnmax = naccn
!
!  combining results to form the radial function characteristics
!  r2c and r2dc and corresponding exponents ir2e and ir2de
        r2c = r2temp * sneun(l + 1) * pcoefn / denom
        iterm = 0
        if(abs(r2c) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r2c)))
        ir2e = ineue(l + 1) + ipcoefn + iterm
        r2c = r2c * ten ** (-iterm)
        r2dc = (r2dcoef1 * r2dtemp * sneun(l + 1) * pdcoefn / denom)* &
             ten ** (ineue(l + 1) + ipdcoefn - ir2e)
        iterm = 0
        if(abs(r2dc) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(r2dc)))
        ir2de = ir2e + iterm
    r2dc = r2dc * ten ** (-iterm)
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 140) jmax, jden, lim, js, jtestm, naccns1, jds, jtestdm, &
                     naccns2, naccn, naccd
#endif
#ifndef SWF_PRECISION_MPFR
140     format(8x,'r2eta: numerator, denominator converged in ', &
               i6,' ,',i6,' terms; ',i6,' terms available.',/, &
               15x,'best r2 at ',i6,' terms with convergence to ',i2, &
               ' digits; ',i2,' digits subtr. error.',/,15x, &
               'best r2d at ',i6,' terms with convergence to ',i2, &
               ' digits; ',i2,' digits subtr. error.',/,15x, &
               'estimated numerator and denominator accuracy is ',i2, &
               ' and ',i2,' digits.')
#endif
end if
        wronca = r1c * r2dc * (ten ** (ir1e + ir2de))
        wroncb = r2c * r1dc * (ten ** (ir2e + ir1de))
        wronc = wronca - wroncb
        wront = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd) / (cc * (x * &
      & x + SW_LITERAL(1.0e0_knd,"1.0e0")))
        nacceta = -int(log10(abs((wronc - wront) / wront) + dec))
        if(nacceta > ndec - 1) nacceta = ndec - 1
        if(nacceta < 0) nacceta = 0
        naccetaw = nacceta
        nacccor = -int(log10(abs((wronca - wroncb) / wronca) + dec))
        if(nacccor < 0) nacccor = 0
        if(nacccor > naccrpl) nacccor = naccrpl
        if(nacccor > 0) nacceta = min(nacceta + nacccor, ndec - numsub)
        if(nacceta < 0) nacceta = 0
        if(nacceta < naccetaw) nacceta = naccetaw
160   if(abs(r2c) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 170
        r2c = r2c * ten
        ir2e = ir2e - 1
170     continue
        if(abs(r2dc) >= SW_LITERAL(1.0e0_knd,"1.0e0")) go to 180
        r2dc = r2dc * ten
        ir2de = ir2de - 1
180     continue
        if(naccn > nacceta) naccnmax = max(naccnmaxp, nacceta)
        return
        end subroutine

!
!
        subroutine cmtql1(n, maxe, d, e, ndec)
!
!  purpose:     to compute the eigenvalues of a complex symmetric
!               tridiagonal matrix
!
!  subroutine published by Jane Cullum and Ralph Willoughby in 'Lanczos
!  algorithsm for Large symmetric eigenvalue computations,' 2002;
!  I have removed the parameter ierr from the call statement and set
!  it initially equal to zero. I also relabeled the subdiagonal elements
!  e prior to input rather than after input.
!
!  parameters:
!
!     input:    n   : order of the matrix
!               maxe: dimension of both vectors d and e
!               d   : diagonal elements of the tridiagonal matrix
!               e   : subdiagonal elements of the matrix,
!                     beginning with e(1); e(n) is set equal to zero
!               ndec: precision for real(kind)
!
!     output:   d  : eigenvalues
!

    integer :: i, i1, ierr, j, l, m, maxe, mml, n, ndec
!
        SW_REAL machep, eps, temp, t0, t1, zero, half, one, two
        SW_COMPLEX d(maxe), e(maxe), b, c, f, g, p, r, s, w, czero, cone
!
        machep = SW_LITERAL(10.0e0_knd,"10.0e0") ** (-ndec)
        eps = SW_LITERAL(100.0e0_knd,"100.0e0") * machep
        zero = SW_LITERAL(0.0e0_knd,"0.0e0")
        half = SW_LITERAL(0.5e0_knd,"0.5e0")
        one = SW_LITERAL(1.0e0_knd,"1.0e0")
        two = SW_LITERAL(2.0e0_knd,"2.0e0")
        czero = SW_CONVERT_COMPLEX(zero, zero, knd)
        cone = SW_CONVERT_COMPLEX(one, zero, knd)
        ierr = 0
        e(n) = czero
          do 140 l = 1, n
          j = 0
20          do 30 m = l, n
            if(m == n) go to 40
            temp = abs(d(m)) + abs(d(m + 1))
            if(abs(e(m)) <= temp * machep) go to 40
30          continue
40        p = d(l)
          if(m == l) go to 100
          if(j == 100) go to 150
          j = j + 1
          g = (d(l + 1) - p) * half
          t0 = abs(g)
          t1 = abs(e(l))
          if(t0 > t1) go to 50
          w = g / e(l)
          r = sqrt(cone + w * w)
          t0 = abs(w + r)
          t1 = abs(w - r)
          temp = one
          if(t1 > t0) temp = -one
          g = d(m) - p + e(l) / (w + temp * r)
          go to 60
50        continue
          w = e(l) / g
          r = sqrt(cone + w * w)
          t0 = sqrt(cone + r)
          t1 = sqrt(cone - r)
          temp = one
          if(t1 > t0) temp = -one
          g = d(m) - p + w * e(l) / (cone + temp * r)
60        continue
          s = cone
          c = -cone
          p = czero
          mml = m - l
            do 90 i1 = 1, mml
            i = m - i1
            f = s * e(i)
            b = -c * e(i)
            t0 = abs(g)
            t1 = abs(f)
            if(t1 > t0) go to 70
            w = f / g
            r = sqrt(cone + w * w)
            e(i + 1) = g * r
            c = cone / r
            s = w * c
            go to 80
70          continue
            w = g / f
            r = sqrt(cone + w * w)
            e(i + 1) = f * r
            s = cone / r
            c = w * s
80          continue
            temp = abs(w) ** 2 + one
            t0 = sqrt(temp)
            t1 = abs(r)
            ierr = -l
            if(t1 <= eps * t0) go to 160
            ierr = 0
            g = d(i + 1) - p
            r = (d(i) - g) * s + two * c * b
            p = s * r
            d(i + 1) = g + p
            g = b - c * r
90          continue
          d(l) = d(l) - p
          e(l) = g
          e(m) = zero
          go to 20
100    if(l == 1) go to 120
            do 110 i1 = 2, l
            i = l + 2 - i1
            if(abs(p) >= abs(d(i - 1))) go to 130
            d(i) = d(i - 1)
110         continue
120       i = 1
130       d(i) = p
140       continue
        go to 160
150     ierr = l
160     return
        end subroutine
!
!
        subroutine eigorder(c, n, np, np2, f, g, m, lnum, limeig, eigst, lipl, &
                            liplp, lips)
!
!  purpose:     to order the starting values of the eigenvalues so that
!               the magnitudes of the resulting radial functions change
!               smoothly with increasing order.
!
!  parameters:
!
!     input:
!               c     : complex size parameter
!               n     : number of even starting values and the
!                       number of odd starting values obtained
!                       from the tridiagonal matrices
!               np    : dimension of f and g
!               np2   : dimension of eigst
!               f     : vector of unordered even starting values
!               g     : vector of unordered odd starting values
!               m     : value of m
!               lnum  : number of values of l-m for which spheroidal
!                       functions are desired, dimension of eigst
!               limeig: number of eigenvalue estimates that are desired
!
!     output:   eigst : array of ordered eigenvalue estimates,
!                       either lnum values or 2*imax values,
!                       whichever is smaller
!               lipl  : maximum value of l-m+1 for which eigenvalue
!                       estimates are either negative or paired
!               liplp : value of l-m+1 following prolate-like
!                       eigenvalues
!               lips  : value of l-m+1 for the first prolate-like
!                       eigenvalue or the first non-paired eigenvalue
!                       if there are no prolate-like eigenvalues
!
    integer :: i, iflag, ilimit, imax, is, isav, iupp, j, jci, jmin
    integer :: k, ka, limeig, limp, limpl, limpsav, lipl, liplp, lips, lnum
    integer :: m, n, nf, ng, nmax, np, np2
#ifdef SWF_PRECISION_MPFR
    SW_REAL :: cm2
#else
    ! Preserve the native default-real temporaries used by the original recurrence.
    real(kind=kind(1.0)) :: cm2
#endif
        SW_REAL testpr, testpi
        SW_COMPLEX c, cp, eigst(np2), f(np), g(np), fp(np), gp(np), p, testp, &
                     temp
!
        imax = limeig / 2
        if(2 * (limeig / 2) /= limeig) imax = imax + 1
        iupp = min(imax, lnum / 2 + 1)
        cm2 = abs(c) ** 2
        lipl = 0
!
!  order even eigenvalues in ascending real part and retain imax of them
          do i = 1, n - 1
          k = i
          p = f(i)
            do j = i + 1, n
              if(SW_CONVERT_REAL(f(j)) < SW_CONVERT_REAL(p)) then
              k = j
              p = f(j)
              end if
            end do
            if(k /= i) then
            f(k) = f(i)
            f(i) = p
            end if
          end do
!
!  order odd eigenvalues in ascending real part and retain imax of them
          do i = 1, n - 1
          k = i
          p = g(i)
            do j = i + 1, n
              if(SW_CONVERT_REAL(g(j)) < SW_CONVERT_REAL(p)) then
              k = j
              p = g(j)
              end if
            end do
            if(k /= i) then
            g(k) = g(i)
            g(i) = p
            end if
          end do
!
!  determine eigenvalues with negative real parts
        limp = 0
        limpl = 0
          do i = 1, imax
            if(SW_CONVERT_REAL(f(i)) < SW_LITERAL(0.0e0_knd,"0.0e0") .and. SW_CONVERT_REAL(g(i)) < &
      & SW_LITERAL(0.0e0_knd,"0.0e0")) &
                limpl = limpl + 1
            if(SW_CONVERT_REAL(f(i)) < SW_LITERAL(0.0e0_knd,"0.0e0") .or. SW_CONVERT_REAL(g(i)) < &
      & SW_LITERAL(0.0e0_knd,"0.0e0")) then
            limp = limp + 1
            else
            go to 10
            end if
          end do
10      continue
!
!  Identify any paired eigenvalues other than those
!  with negative real parts
!
        ilimit = limp + 1
        jci = aimag(c)
        iflag = 0
          do i = ilimit, imax
          jmin = max(i - jci, limp + 1)
          limpsav = limp
            do j = jmin, imax
            if(abs(SW_CONVERT_REAL(f(i)) - SW_CONVERT_REAL(g(j)))/ &
                 abs(SW_CONVERT_REAL(f(i))) > SW_LITERAL(0.001e0_knd,"0.001e0")) go to 20
            if(aimag(c) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. abs(aimag(f(i)) - aimag(g(j)))/ &
                 abs(aimag(f(i))) > SW_LITERAL(0.001e0_knd,"0.001e0")) go to 20
            limp = limp + 1
            limpl = limpl + 1
            temp = f(i)
              do k = i, limp + 1,-1
              f(k) = f(k - 1)
              end do
            f(limp) = temp
            temp = g(j)
              do k = j, limp + 1,-1
              g(k) = g(k - 1)
              end do
            g(limp) = temp
            go to 30
20          continue
            end do
          if(limp == limpsav .and. iflag == 1 .and. i - is > jci) go to 40
            if(limp == limpsav .and. iflag == 0) then
            iflag = 1
            is = i
            end if
30        continue
          end do
40      continue
        lipl = limp + limp
        lips = limp + limp + 1
!
!  locate prolate-like eigenvalues
        nmax = int(abs(aimag(c))) / 2
        nf = 0
        ng = 0
        if(nmax == 0) go to 130
        cp = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),-SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * c
          do j = 1, nmax
          ka = j - 1
          n = 2 * (j - 1) + 1
          testp = n * cp + m * m - (n * n + 5) / SW_LITERAL(8.0e0_knd,"8.0e0")- &
                 n * (n * n + 11 - 32 * m * m) / (SW_LITERAL(64.0e0_knd,"64.0e0") * cp)
          testpr = SW_CONVERT_REAL(testp)
          testpi = aimag(testp)
          if(2 * (ka / 2) /= ka) go to 70
            do i = limpl + 1, imax
            if(abs((SW_CONVERT_REAL(f(i)) - testpr) / SW_CONVERT_REAL(f(i))) > SW_LITERAL(0.02e0_knd,"0.02e0")) &
               go to 60
            if(aimag(c) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. abs((aimag(f(i)) - testpi)/ &
               aimag(f(i))) > SW_LITERAL(0.02e0_knd,"0.02e0")) go to 60
            nf = nf + 1
            fp(nf) = f(i)
            isav = i
              do k = i, imax - nf
              f(k) = f(k + 1)
              end do
            go to 90
60          continue
            end do
          go to 100
70          do i = limpl + 1, imax
            if(abs((SW_CONVERT_REAL(g(i)) - testpr) / SW_CONVERT_REAL(g(i))) > SW_LITERAL(0.02e0_knd,"0.02e0")) &
               go to 80
            if(aimag(c) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. abs((aimag(g(i)) - testpi)/ &
               aimag(g(i))) > SW_LITERAL(0.02e0_knd,"0.02e0")) go to 80
            ng = ng + 1
            gp(ng) = g(i)
              do k = i, imax - ng
              g(k) = g(k + 1)
              end do
            go to 90
80          continue
            end do
          go to 100
90        continue
          end do
100      continue
!
!  place prolate-like eigenvalues in series after last
!  paired eigenvalue or last eigenvalue with negative real
!  part if pairing ends before this
         if(nf == 0) go to 120
           i = limp + 1
             do j = imax - nf, i,-1
             f(j + nf) = f(j)
             end do
             do j = 1, nf
             f(i + j - 1) = fp(j)
             end do
             do j = imax - ng, i,-1
             g(j + ng) = g(j)
             end do
             do j = 1, ng
             g(i + j - 1) = gp(j)
             end do
             lips = i + i - 1
120      continue
130        do i = 1, iupp
           eigst(i + i - 1) = f(i)
             if(i + i <= limeig) then
             eigst(i + i) = g(i)
             end if
           end do
         liplp = lips + nf + ng
         return
         end subroutine
!
!
        subroutine conver (l, m, lnum, cc, limd, blist, glist, blist1, glist1, &
                           ndec, ndec1, maxd, ioprad, minacc, eigest, eigmat, &
                           lipl, lips, liplp, match, eigp, eign, kindd, kindq, &
                           eigval, enr, ienr, itestm, naccre, ieigt, iopeig, &
                           iflag, kflag)
!
!  purpose:     To determine a converged eigenvalue using the
!               boukwamp method.
!  parameters:
!
!     input:    l     : l
!               m     : m
!               lnum  : number of l values desired
!               cc    : complex c
!               limd  : number of enr values computed
!               blist : array of coefficients used in recursion relation
!                       (for knd arithmetic)
!               glist : array of coefficients used in recursion relation
!                       (for knd arithmetic)
!               blist1: array of coefficients used in recursion relation
!                       (for knd1 arithmetic)
!               glist1: array of coefficients used in recursion relation
!                       (for knd1 arithmetic)
!               ndec  : number of decimal digits for real(knd)
!               ndec1 : number of decimal digits for real(knd1)
!               maxd  : dimension of enr,blist,glist arrays
!               ioprad: integer input equal to 0 if no radial functions
!                       are desired, equal to 1 if only radial functions
!                       of the first kind are desired, or equal to 2
!                       if radial functions of both the first and second
!                       kinds are desired
!               minacc: minacc desired accuracy
!               eigest: estimate of eigenvalue using extrapolation of
!                       the four previous eigenvalues of the same parity
!                       for l-m+1 greater than 8 and less than lipl+1.
!               eigmat: estimate of the eigenvalue obtained from matrix
!                       output values for l-m+1 up to max(67,4*nbp/3).
!                       for higher values of l-m+1, this estimate is
!                       given by extrapolation of the four previous
!                       eigenvalues.
!               lipl  : maximum value of l-m+1 for which eigenvalue
!                       estimates are either negative or paired
!               lips  : value of l-m+1 for first prolate-like
!                       eigenvalue, if there are any
!               liplp : value of l-m+1 immediately following the
!                       prolate-like eigenvalues
!               match : number of leading decimal digits of agreement
!                       between the matrix estimate for this eigenvalue
!                       and the matrix estimate for the eigenvalue of
!                       the neighboring l, either l + 1 if l - m is even
!                       or l - 1 if l - m is odd. Set equal to zero if
!                       l - m + 1 is greater than lipl
!               eigp  : previous eigenvalue of same parity
!               eign  : estimate of next eigenvalue of same parity
!               kindd : number of bytes for real data in double
!                       precision
!               kindq : number of bytes for real data in quadruple
!                       precision
!
!     output:   eigval: converged eigenvalue
!               enr   : array of scaled ratios of successive d
!                       coefficientss
!               ienr  : index n of last d constant ratio used
!                       in computing first term in the denominator
!                       of the eigenvalue correction
!               itestm: number of matching digits for the forward and
!                       backward recursion for d coefficient ratios
!               naccre: estimated accuracy of d coefficients based on
!                       degree of convergence of eigenvalue or
!                       on the value of match (see above for the
!                       definition of match)
!               ieigt : integer vector used in a test in subroutine
!                       main to make sure that none of the lnum
!                       eigenvalues for a given value of m is a
!                       duplicate of another one of the same parity.
!                       If this happens, an error message is written
!                       to file 60 giving the values of l where the
!                       duplication occurred. Such duplication shows
!                       that an eigenvalue is missing and the function
!                       values for that m should not be used.
!
!     input/
!     output    iopeig: equal to unity for values of l-m+1 up to lipl
!                       when eigest is more accurate than eigmat;
!                       otherwise equal to zero. separate value for
!                       l-m even and for l-m odd.
!               iflag : equal to zero when the converged eigenvalue
!                       is used for the eigenvalue; equal to unity if
!                       the estimate for the eigenvalue is used for
!                       the eigenvalue
!               kflag : flag used to control the use of knd = 16
!                       arithmetic when running coblfcn in knd = 8
!                       mode with option to use knd = 16 arithmetic
!                       in the Bouwkamp procedure.
!                       equal to one when Bouwkamp procedure is run
!                       in knd = 16 arithmetic.
!                       equal to zero or two when it is run in knd = 8
!                       arithmetic.
!
    integer :: i, icheck, icheck1, icheck2, ienr, ienrs, iesub, ifc, ifcs, iflag
    integer :: iglim, int1, int1s, int2, int2s, int3, int4, int5, iopeig, iopeigs
    integer :: ioprad, ip, ipi, irio, itest, itestm, itry, iw1, iw15, ix
    integer :: kflag, kindd, kindq, l, lim2, limd, limdb, lipl, liplp, lips
    integer :: lm2, lmtest, lnum, m, match, maxd, minacc, n, naccre, nbp
    integer :: ndec, ndec1, nlim, nlimp
!
!  real(knd) scalars
        SW_REAL c, dec, eigdec, ten
        SW_REAL1 dec1, eigdec1, eigdec2
!
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, cora, corb, de, dl, eign, eigp, eigstart, eigs, &
                     eigest, eigmat, eigval, enrc, blist(maxd), enr(maxd), &
                     enrf(maxd), glist(maxd)
        SW_COMPLEX1 cora1, corb1, de1, dl1, eigval1, enrc1, blist1(maxd), &
                      enr1(maxd), glist1(maxd)
!  integer array
        integer ieigt(lnum)
!
        c = abs(cc)
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        nbp = int(2 * (SW_CONVERT_REAL(cc) + aimag(cc)) / SW_LITERAL(3.1416,"3.1416"))
        dec = ten ** (-ndec - 1)
        eigdec = dec * SW_LITERAL(100.0e0_knd,"100.0e0")
        eigstart = eigmat
        if(l - m + 1 > lipl) iopeig = 0
        if(iopeig == 1) eigstart = eigest
        eigval = eigstart
        dec1 = SW_LITERAL(10.0e0_knd1,"10.0e0") ** (-ndec1 - 1)
        eigdec1 = dec1 * SW_LITERAL(100.0e0_knd1,"100.0e0")
        eigdec2 = dec * SW_LITERAL(100.0e0_knd,"100.0e0")
        eigval1 = eigval
        lm2 = (l - m) / 2
        lmtest = max(50, nbp)
        limdb = 2 * ienr + 20
        if(l == m .or. l == m + 1) limdb = 2 * ienr
        if(limdb > limd) limdb = limd
!
!  begin Bouwkamp procedure
        iflag = 0
        ix = l - m - 2 * lm2
        ifc = 1
        lim2 = limdb / 2 - ix
        iglim = lim2 + 1
        irio = lm2 + 1
        iw1 = lm2 + 2
        itry = 1
        if(kflag == 1) go to 80
40      enr(1) = eigval - glist(1)
        if(lm2 < 1) go to 45
!
!  evaluate the continued fraction
          do i = 1, lm2
          enr(i + 1) = -blist(i) / enr(i) - glist(i + 1) + eigval
          end do
45      enr(lim2) = -blist(lim2) / (glist(iglim) - eigval)
        iw15 = lim2 - 1
        ip = iw1 + iw15
        if(iw15 < iw1) go to 50
!
!  evaluate the continued fraction
          do i = iw1, iw15
          ipi = ip - i
          enr(ipi) = -blist(ipi) / (glist(ipi + 1) - eigval + enr(ipi + 1))
          end do
50      enrc = -blist(irio) / (glist(irio + 1) - eigval + enr(irio + 1))
        de = enrc * enrc / blist(irio)
        corb = de
        if(lim2 < iw1) go to 55
!
!  compute first sum in the denominator of the correction
          do i = iw1, lim2
          de = enr(i) * enr(i) / blist(i) * de
          corb = corb + de
          if(abs(de / corb) < dec) go to 55
          end do
55      ienr = i
        if(ienr < lim2 - 10 .and. l > m + 1) ienr = lim2 - 12
        de = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        cora = de
        if(lm2 == 0) go to 60
!
!  compute second term in the denominator of the correction
          do i = 1, lm2
          de = blist(irio - i) / (enr(irio - i) * enr(irio - i)) * de
          cora = cora + de
          if(abs(de / cora) < dec) go to 60
          end do
!
!  compute the correction to the eigenvalue
60      dl = (enrc - enr(irio) + dec) / (cora + corb + dec)
        eigval = dl + eigval
!
!  eigenvalue accurate enough?
        if(abs(dl / eigval) < eigdec) go to 70
        if(abs((enrc - enr(irio)) / enrc) < eigdec) go to 70
        ifc = ifc + 1
        if(ifc <= 20) go to 40
70      continue
        int1 = -int(log10(abs(dl / eigval) + dec))
        int5 = -int(log10(abs((cora + corb) * eigval / enrc) + dec))
        int2 = -int(log10(abs((eigval - eigstart) / eigval) + dec))
        if(kflag == 0 .and. int5 > 0 .and. int2 > 2) kflag = 1
          if(kflag == 1) then
          eigval1 = eigstart
          ifc = 1
          go to 80
          else
          go to 120
          end if
75      continue
80      enr1(1) = eigval1 - glist1(1)
        if(lm2 < 1) go to 85
!
!  evaluate the continued fraction
          do i = 1, lm2
          enr1(i + 1) = -blist1(i) / enr1(i) - glist1(i + 1) + eigval1
          end do
85      enr1(lim2) = -blist1(lim2) / (glist1(iglim) - eigval1)
        iw15 = lim2 - 1
        ip = iw1 + iw15
        if(iw15 < iw1) go to 90
!
!  evaluate the continued fraction
          do i = iw1, iw15
          ipi = ip - i
          enr1(ipi) = -blist1(ipi) / (glist1(ipi + 1) - eigval1 + enr1(ipi + 1))
          end do
90      enrc1 = -blist1(irio) / (glist1(irio + 1) - eigval1 + enr1(irio + 1))
        de1 = enrc1 * enrc1 / blist1(irio)
        corb1 = de1
        if(lim2 < iw1) go to 95
!
!  compute first sum in the denominator of the correction
          do i = iw1, lim2
          de1 = enr1(i) * enr1(i) / blist1(i) * de1
          corb1 = corb1 + de1
          if(abs(de1 / corb1) < dec1) go to 95
          end do
95      ienr = i
        ienrs = ienr
        if(ienr < lim2 - 10 .and. l > m + 1) ienr = lim2 - 12
        de1 = SW_LITERAL(1.0e0_knd1,"1.0e0")
        cora1 = de1
        if(lm2 == 0) go to 100
!
!  compute second term in the denominator of the correction
          do i = 1, lm2
          de1 = blist1(irio - i) / (enr1(irio - i) * enr1(irio - i)) * de1
          cora1 = cora1 + de1
          if(abs(de1 / cora1) < dec1) go to 100
          end do
!
!  compute the correction to the eigenvalue
100     dl1 = (enrc1 - enr1(irio) + dec1) / (cora1 + corb1 + dec1)
        eigval1 = dl1 + eigval1
!
!  eigenvalue accurate enough?
        if(abs(dl1 / eigval1) < eigdec2) go to 110
        if(abs((enrc1 - enr1(irio)) / enrc1) < eigdec1) go to 110
        ifc = ifc + 1
        if(ifc <= 20) go to 80
110     continue
        int1 = -int(log10(abs(dl1 / eigval1) + dec1))
        eigval = eigval1
        int5 = -int(log10(abs((cora1 + corb1) * eigval1 / enrc1) + dec1))
        if(kflag == 1 .and. l > nbp .and. l > liplp .and. int5 < 1) kflag = 2
120     continue
        iflag = 0
        if(int1 > ndec) int1 = ndec
        int2 = -int(log10(abs((eigval - eigstart) / eigval) + dec))
        if(int2 > ndec) int2 = ndec
        if(int2 < 3 .and. (l - m + 1 < lips .or. l - m + 1 >= liplp)) iflag = 1
        if(int2 < 1 .and. l - m + 1 >= lips .and. l - m + 1 < liplp) iflag = 1
          if(iflag == 1 .and. int1 > 5) then
          if(SW_CONVERT_REAL(eigval) > SW_CONVERT_REAL(eigp) .and. SW_CONVERT_REAL(eigval) < SW_CONVERT_REAL(eign) &
              .and. int1 > 5) iflag = 0
          end if
            if(iflag == 1 .and. itry == 2) then
            icheck = -int(log10(abs((eigval - eigs) / eigval) + dec))
            if(icheck > 5) iflag = 0
            end if
            if(iflag == 1 .and. itry == 2) then
            icheck1 = -int(log10(abs((eigs - eigstart) / eigs) + dec))
            icheck2 = -int(log10(abs((eigval - eigstart) / eigval) + dec))
              if(icheck1 > icheck2) then
              eigval = eigs
              int1 = int1s
              int2 = int2s
              ifc = ifcs
              if(int1s > 5) iflag = 0
              end if
            end if
          if(iflag == 1 .and. itry == 1 .and. (int1 > 5 .or. ifc == 21) .and. &
                match < 6) then
          eigs = eigval
          eigval = eigp + SW_LITERAL(0.5e0_knd,"0.5e0") * (eign - eigp)
          ifcs = ifc
          ifc = 1
          itry = 2
          int1s = int1
          int2s = int2
          if(kflag /= 1) go to 40
            if(kflag == 1) then
            eigval1 = eigval
            go to 80
            end if
          end if
        itry = 1
        if(int2 < match - 2 .and. iopeig == 0) iflag = 1
        if(int2 > int1) iflag = 1
        iopeigs = iopeig
        iopeig = 0
          if(l - m + 1 < lipl - 1 .and. match > 3) then
            if(iopeig == 0) then
            int4 = -int(log10(abs((eigval - eigest) / eigval)+ &
                 dec))
            int3 = int2
            end if
            if(iopeig == 1) then
            int3 = -int(log10(abs((eigval - eigmat) / eigval)+ &
                 dec))
            int4 = int2
            end if
          if(int4 > max(4, int3)) iopeig = 1
          if(int3 >= int4) iopeig = 0
          end if
        if(iflag == 1) eigval = eigstart
140     continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(knd == kindd .and. ioprad /= 0 .and. iflag == 0) write(40, 150) l, &
                 eigval, eigstart
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindd .and. ioprad == 0 .and. iflag == 0) write(50, 150) l, &
                 eigval, eigstart
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindq .and. ioprad /= 0 .and. iflag == 0) write(40, 155) l, &
                 eigval, eigstart
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindq .and. ioprad == 0 .and. iflag == 0) write(50, 155) l, &
                 eigval, eigstart
#endif
#ifndef SWF_PRECISION_MPFR
150     format(1x,'l =',i5, 6x,'eigenvalue =',e23.14, e23.14,/,16x, &
                     ' estimate =',e23.14, e23.14)
#endif
#ifndef SWF_PRECISION_MPFR
155     format(1x,'l =',i5, 6x,'eigenvalue =',e39.30, e39.30,/,16x, &
                     ' estimate =',e39.30, e39.30)
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindd .and. ioprad /= 0 .and. iflag == 1) write(40, 160) l, &
                eigstart
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindd .and. ioprad == 0 .and. iflag == 1) write(50, 160) l, &
                eigstart
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindq .and. ioprad /= 0 .and. iflag == 1) write(40, 165) l, &
                eigstart
#endif
#ifndef SWF_PRECISION_MPFR
        if(knd == kindq .and. ioprad == 0 .and. iflag == 1) write(50, 165) l, &
                eigstart
#endif
#ifndef SWF_PRECISION_MPFR
160     format(1x,'l =',i5, 6x,'eigenvalue =',e23.14, e23.14' obtained' &
                     ' from tridiagonal matrix')
#endif
#ifndef SWF_PRECISION_MPFR
165     format(1x,'l =',i5, 6x,'eigenvalue =',e39.30, e39.30,/,30x, &
                     ' obtained from tridiagonal matrix')
#endif
end if
        if(iflag == 0) naccre = min(int1, ndec)
        if(iflag == 1) naccre = max(int2, match)
        if(naccre > ndec) naccre = ndec
        if(iflag == 0) ieigt(l - m + 1) = max(5, int1 - 2)
        if(iflag == 1) ieigt(l - m + 1) = max(5, match - 1)
        ieigt(l - m + 1) = min(8, ieigt(l - m + 1))
!
!  calculate the d coefficient ratios (enr)
        lim2 = limd / 2 - ix
        iesub = 0
          if(lm2 == 0 .and. SW_CONVERT_REAL(cc) > SW_LITERAL(50.0e0_knd,"50.0e0")) then
          iesub = -int(log10(abs((eigval - glist(1)) / eigval) + dec))
          end if
        if(SW_CONVERT_REAL(cc) > SW_LITERAL(50.0e0_knd,"50.0e0") .and. iesub < 4) go to 200
        enr(lim2) = -blist(lim2) / (glist(lim2 + 1) - eigval)
          do i = lim2 - 1, lm2 + 1,-1
          enr(i) = -blist(i) / (glist(i + 1) - eigval + enr(i + 1))
          end do
        if(lm2 == 0) go to 190
        enr(1) = eigval - glist(1)
        if(lm2 == 1) go to 190
          do n = 2, lm2
          enr(n) = -blist(n - 1) / enr(n - 1) - glist(n) + eigval
          end do
190     continue
        itestm = ndec
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(ioprad /= 0) write(40, 195) lim2, naccre
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioprad == 0) write(50, 195) lim2, naccre
#endif
#ifndef SWF_PRECISION_MPFR
195     format(7x, i7,' d coefs. estimated eigenvalue accuracy is ', &
               i3,' digits')
#endif
end if
        go to 260
200     enr(lim2) = -blist(lim2) / (glist(lim2 + 1) - eigval)
          do 210 i = lim2 - 1, 1,-1
          enr(i) = -blist(i) / (glist(i + 1) - eigval + enr(i + 1))
210       continue
        enrf(1) = eigval - glist(1)
        nlim = 1
        itestm = -int(log10(abs((enrf(1) - enr(1)) / enrf(1))+ &
                 dec))
        if(itestm < 0) itestm = 0
        if(itestm >= ndec) go to 230
          do 220 n = 2, lim2
          enrf(n) = -blist(n - 1) / enrf(n - 1) - glist(n) + eigval
          itest = -int(log10(abs((enrf(n) - enr(n)) / enrf(n))+ &
                 dec))
          if(itest < 0) itest = 0
          if(itest < itestm - 4) go to 230
          if(itest <= itestm) go to 220
          itestm = itest
          nlim = n
          if(itestm >= ndec) go to 230
220       continue
230     nlimp = 2 * (nlim - 1) + ix
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(ioprad /= 0) write(40, 240) lim2, itestm, nlimp, naccre
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioprad == 0) write(50, 240) lim2, itestm, nlimp, naccre
#endif
#ifndef SWF_PRECISION_MPFR
240     format(7x, i7,' d coefs. Forward and backward recursion d ', &
               'ratios match to ',i2,' digits at n = ',i6,/,24x, &
               'estimated eigenvalue accuracy is ',i3,' digits')
#endif
end if
          do 250 n = 1, nlim
          enr(n) = enrf(n)
250       continue
260     continue
        return
        end subroutine
!
!
        subroutine dnorm (l, m, cc, ndec, nex, limd, maxd, enr, ioprad, iopang, &
                          dc01, idc01, dfnorm, idfe, dmlf, idmlfe, dmfnorm, &
                          idmfe, dmlmf, idmlmfe, dmsnorm, idmse, dmlms, &
                          idmlmse, jnorm, jsubf, jsubmf, jsubms)
!
!  purpose:     To compute d coefficient ratios from n values and to
!               calculate the normalization of the d coefficients.
!
!  parameters:
!
!     input:    l       : l
!               m       : m
!               cc      : complex c
!               ndec    : number of decimal digits available in
!                         real arithmetic
!               nex     : maximum exponent in real arithmetic
!               limd    : approximately twice the maximum number
!                         of terms available to be taken in the sum
!               maxd    : dimension of enr array
!               enr     : array of ratios of scaled d coefficients
!               ioprad  : set equal to zero if no radial functions are
!                         desired; set equal to 1 if only radial
!                         functions of the first kind are desired;
!                         set equal to 2 if their first derrivatives
!                         are also desired
!               iopang  : set equal to zero if no angular functions
!                         are desired; set equal to 1 if only angular
!                         functions are desired; set equal to 2 if
!                         their first derivatives are also desired
!
!     output:   enr     : array of ratios of d coefficients.
!                         enr(i) = ratio of the d coefficient with
!                         subscript 2*i+ix to the d coefficient with
!                         subscript 2*(i-1)+ix. Here ix =0 when l-m is
!                         even and ix=1 when l-m is odd.
!                         If the user needs the d coefficent ratios,
!                         they are available below right before
!                         statement 20.
!               dc01    : characteristic of ratio of first d
!                         coefficient (either d0 or d1, depending on
!                         whether l-m is even or odd) to the d
!                         coefficient of order equal to l-m
!               idc01   : exponent associated with dc01
!               dfnorm  : characteristic of Flammer normalization sum of
!                         d coefficients. equal to the reciprocal of
!                         the value of the d coefficient d(n = l - m)
!                         using this normalization for the angular
!                         functions
!               idfe    : exponent associated with dfnorm
!               dmlf    : characteristic of the d coefficient with index
!                         l-m in the Flammer normalization
!               idmlfe  : exponent associated with dmlf
!               dmfnorm : characteristic of Morse-Feshbach normalization
!                         sum of the d coefficients. equal to the
!                         reciprocal of the value of the d coefficient
!                         d(n = l - m) using this normalization for the
!                         angular functions
!               idmfe   : exponent associated with dmfnorm
!               dmlmf   : characteristic of the d coefficient with index
!                         l-m in the Morse-Feshbach normalization
!               idmlmfe : exponent associated with dmlmf
!               dmsnorm : characteristic of Meixner-Schafke normalization
!                         sum of the d coefficients. equal to the
!                         reciprocal of the value of the d coefficient
!                         d(n = l - m) using this normalization for the
!                         angular functions
!               idmse   : exponent associated with dmsnorm
!               dmlms   : characteristic of the d coefficient with index
!                         l-m in the Meixner-Schafke normalization
!               idmlmse : exponent associated with dmlms
!               jnorm   : maximum index of enr required for convergence
!                         of dfnorm and dmfnorm
!               jsubf   : effective number of decimal digits of subtraction
!                         error incurred in calculating dfnorm
!               jsubmf  : effective number of decimal digits of subtraction
!                         error incurred in calculating dmfnorm
!               jsubms  : effective number of decimal digits of subtraction
!                         error incurred in calculating dmsnorm
!
    integer :: i, idc01, idfe, idmfe, idmlfe, idmlmfe, idmlmse, idmse, iflag, iopang
    integer :: ioprad, ir1tempe, iterm, ix, j, jcor, jf, jflag, jj, jlow
    integer :: jmf, jn, jnorm, jsubf, jsubi, jsubmf, jsubms, jsubr, jterm, kjl
    integer :: kkjl, l, lim2, limd, lm2, m, maxd, mml, nbp, ndec
    integer :: nex, nfac
#ifdef SWF_PRECISION_MPFR
    SW_REAL :: aj2
#else
    ! Preserve the native default-real temporaries used by the original recurrence.
    real(kind=kind(1.0)) :: aj2
#endif
!
!  real(knd) scalars
        SW_REAL aj, arr, c, dec, ea, fterm, rm2, rm2m1, rm2m3, rm2p1, sgn, sumpr, &
                  sumpi, ten, teste, testeo
!
!  complex(knd) scalars and array
        SW_COMPLEX cc, coef, csq, dfnorm, dmlf, dmfnorm, dmlmf, dmsnorm, &
                     dmlms, dc01, enr(maxd), term
!
        c = abs(cc)
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        rm2 = m + m
        rm2m1 = m + m - 1
        rm2p1 = m + m + 1
        rm2m3 = m + m - 3
        dec = ten ** (-ndec - 1)
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** nfac
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        ir1tempe = 0
        nbp = int(2 * (SW_CONVERT_REAL(cc) + aimag(cc)) / SW_LITERAL(3.1416,"3.1416"))
        csq = cc * cc
        lm2 = (l - m) / 2
        ix = l - m - 2 * lm2
        mml = m + m - 1 + ix
        lim2 = limd / 2 - ix
        sgn = SW_LITERAL(1.0e0_knd,"1.0e0")
        do 20 i = 1, lim2
          arr = ix + i + i
          ea = arr + arr + rm2
          enr(i) = -(ea - SW_LITERAL(1.0e0_knd,"1.0e0")) * (ea + SW_LITERAL(1.0e0_knd,"1.0e0")) * enr(i) / ((arr &
      & + rm2)* &
                   (arr + rm2 - SW_LITERAL(1.0e0_knd,"1.0e0")) * csq)
            if(i <= lm2) then
            if(SW_CONVERT_REAL(enr(i)) < (SW_LITERAL(0.0e0_knd,"0.0e0"))) sgn = sgn * (-SW_LITERAL(1.0e0_knd,"1.0e0"))
            end if
20        continue
!
!  compute the Morse-Feshbach normalizing factor
        term = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        dmfnorm = term
        sumpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        jlow = l - m + 2
        jterm = lm2
        iflag = 0
        idmfe = 0
        fterm = dmfnorm
          do 30 j = jlow, limd, 2
          aj = j
          jterm = jterm + 1
          term = term * (aj + rm2) * enr(jterm) * (aj + rm2 - SW_LITERAL(1.0e0_knd,"1.0e0"))/ &
               (aj * (aj - SW_LITERAL(1.0e0_knd,"1.0e0")))
          if(SW_CONVERT_REAL(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpr = sumpr + SW_CONVERT_REAL(term)
          if(aimag(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpi = sumpi + aimag(term)
          dmfnorm = dmfnorm + term
          if(abs(term / dmfnorm) < dec) go to 40
          if(abs(dmfnorm) < teste) go to 30
          dmfnorm = dmfnorm * testeo
          term = term * testeo
          sumpr = sumpr * testeo
          sumpi = sumpi * testeo
          idmfe = idmfe + nfac
          iflag = 1
30        continue
40      jlow = l - m
        jmf = jterm
        if(jlow < 2 .or. iflag == 1) go to 60
        term = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        jterm = lm2
          do 50 j = jlow, 2,-2
          aj = j
          term = term * aj * (aj - SW_LITERAL(1.0e0_knd,"1.0e0")) / ((aj + rm2 &
               -SW_LITERAL(1.0e0_knd,"1.0e0")) * (aj + rm2) * enr(jterm))
          if(SW_CONVERT_REAL(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpr = sumpr + SW_CONVERT_REAL(term)
          if(aimag(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpi = sumpi + aimag(term)
          jterm = jterm - 1
          dmfnorm = dmfnorm + term
          if(abs(term / dmfnorm) < dec) go to 60
50        continue
60      continue
        jsubr = ndec
        if(SW_CONVERT_REAL(dmfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) jsubr= &
                    int(log10(abs(sumpr / SW_CONVERT_REAL(dmfnorm)) + dec))
        if(jsubr < 0) jsubr = 0
        if(jsubr > ndec) jsubr = ndec
        jsubi = 0
        if(aimag(dmfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) jsubi= &
                    int(log10(abs(sumpi / aimag(dmfnorm)) + dec))
        if(jsubi < 0) jsubi = 0
        if(jsubi > ndec) jsubi = ndec
        iterm = 0
        if(abs(dmfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(dmfnorm)))
        idmfe = idmfe + iterm
        dmfnorm = dmfnorm * ten ** (-iterm)
        dmlmf = SW_LITERAL(1.0e0_knd,"1.0e0") / dmfnorm
        idmlmfe = -idmfe
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(ioprad /= 0) write(40, 70) jmf, jsubr, jsubi
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioprad == 0) write(50, 70) jmf, jsubr, jsubi
#endif
#ifndef SWF_PRECISION_MPFR
70      format(15x,'Morse-Feshbach norm. converged', &
               ' in ',i6,' terms with ',i2,' and ',i2,' digits of', &
               ' subtr.',/,23x,'error in the real and imag. parts')
#endif
end if
        jsubmf = jsubr
          if(aimag(cc) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(dmfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) &
              then
          jcor = int(log10(abs(SW_CONVERT_REAL(dmfnorm) / aimag(dmfnorm)) + dec))
          if(jcor >= 0) jsubmf = max(jsubr, jsubi - jcor)
          if(jcor < 0) jsubmf = max(jsubr + jcor, jsubi)
          end if
          if(jsubmf > ndec) jsubmf = ndec
!
!  compute the Flammer normalizing factor
        term = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        sumpr = SW_LITERAL(1.0e0_knd,"1.0e0")
        sumpi = SW_LITERAL(0.0e0_knd,"0.0e0")
        dfnorm = term
        idfe = 0
        iflag = 0
          do 80 j = lm2 + 1, lim2
          jj = j + j + ix
          term = -term * enr(j) * (jj + mml) / (jj - ix)
          dfnorm = dfnorm + term
          if(SW_CONVERT_REAL(term) > SW_LITERAL(0.0e0,"0.0e0") + knd) sumpr = sumpr + SW_CONVERT_REAL(term)
          if(aimag(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpi = sumpi + aimag(term)
          if(abs(term / dfnorm) < dec) go to 90
          if(abs(dfnorm) < teste) go to 80
          dfnorm = dfnorm * testeo
          term = term * testeo
          sumpr = sumpr * testeo
          sumpi = sumpi * testeo
          idfe = idfe + nfac
          iflag = 1
80        continue
90      continue
        jf = min(j, lim2)
        if(lm2 < 1 .or. iflag == 1) go to 110
        term = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do 100 j = lm2, 1,-1
          jj = j + j + ix
          term = -term * (jj - ix) / ((jj + mml) * enr(j))
          dfnorm = dfnorm + term
          if(SW_CONVERT_REAL(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpr = sumpr + SW_CONVERT_REAL(term)
          if(aimag(term) > SW_LITERAL(0.0e0_knd,"0.0e0")) sumpi = sumpi + aimag(term)
          if(abs(term / dfnorm) < dec) go to 110
100       continue
110     continue
        jnorm = max(jf, jmf)
        jsubr = ndec
        if(SW_CONVERT_REAL(dfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) jsubr= &
                  int(log10(abs(sumpr / SW_CONVERT_REAL(dfnorm)) + dec))
        if(jsubr < 0) jsubr = 0
        if(jsubr > ndec) jsubr = ndec
        jsubi = 0
        if(aimag(dfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) jsubi= &
                  int(log10(abs(sumpi / aimag(dfnorm)) + dec))
        if(jsubi < 0) jsubi = 0
        if(jsubi > ndec) jsubi = ndec
        iterm = 0
        if(abs(dfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) iterm = int(log10(abs(dfnorm)))
        idfe = idfe + iterm
        dfnorm = dfnorm * ten ** (-iterm)
        dmlf = SW_LITERAL(1.0e0_knd,"1.0e0") / dfnorm
        idmlfe = -idfe
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(ioprad /= 0) write(40, 120) jf, jsubr, jsubi
#endif
#ifndef SWF_PRECISION_MPFR
        if(ioprad == 0) write(50, 120) jf, jsubr, jsubi
#endif
#ifndef SWF_PRECISION_MPFR
120     format(15x,'Flammer norm. converged in ', &
               i6,' terms with ',i2,' and ',i2,' digits of ', &
               'subt.',/,22x,' error in real and imag. parts.')
#endif
end if
        jsubf = jsubr
          if(aimag(cc) /= SW_LITERAL(0.0e0_knd,"0.0e0") .and. aimag(dfnorm) /= SW_LITERAL(0.0e0_knd,"0.0e0")) then
          jcor = int(log10(abs(SW_CONVERT_REAL(dfnorm) / aimag(dfnorm)) + dec))
          if(jcor >= 0) jsubf = max(jsubr, jsubi - jcor)
          if(jcor < 0) jsubf = max(jsubr + jcor, jsubi)
          end if
          if(jsubf > ndec) jsubf = ndec
!
!  compute the d0(c|ml) or d1(c|ml)
        idc01 = 0
    dc01 = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        if(lm2 == 0) go to 140
          do 130 kjl = 1, lm2
          kkjl = lm2 - kjl + 1
          dc01 = dc01 / enr(kkjl)
            if(abs(dc01) > teste) then
            dc01 = dc01 * testeo
            idc01 = idc01 + nfac
            end if
            if(abs(dc01) < testeo) then
            dc01 = dc01 * teste
            idc01 = idc01 - nfac
            end if
130       continue
        iterm = int(log10(abs(dc01)))
        dc01 = dc01 * (ten ** (-iterm))
        idc01 = idc01 + iterm
140     continue
!
!  compute the Meixner-Schafke normalizing factor
        jflag = 0
        idmse = 0
        coef = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        dmsnorm = coef
        fterm = SW_LITERAL(1.0e0_knd,"1.0e0")
        jlow = l - m + 2
        jterm = lm2
          do 150 j = jlow, limd, 2
          aj = j
          aj2 = aj + aj
          jterm = jterm + 1
          coef = coef * (aj + rm2) * enr(jterm) * (aj + rm2m1) * enr(jterm) &
               *(aj2 + rm2m3) / (aj * (aj - SW_LITERAL(1.0e0_knd,"1.0e0")) * (aj2 + rm2p1))
          dmsnorm = dmsnorm + coef
          fterm = max(fterm, abs(dmsnorm))
          if(abs(coef / dmsnorm) < dec) go to 160
            if(abs(dmsnorm) > teste) then
            dmsnorm = dmsnorm * testeo
            coef = coef * testeo
            idmse = idmse + nfac
            fterm = fterm * testeo
            jflag = 1
            end if
150       continue
160     jlow = l - m
        jn = jterm
        jnorm = max(jnorm, jn)
        if(jlow < 2 .or. jflag == 1) go to 180
        coef = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        jterm = lm2
        j = jlow
          do 170 jj = 2, jlow, 2
          aj = j
          aj2 = aj + aj
          coef = coef * aj * (aj - SW_LITERAL(1.0e0_knd,"1.0e0")) * (aj2 + rm2p1) / ((aj2 + rm2m3)* &
                  enr(jterm) * enr(jterm) * (aj + rm2) * (aj + rm2m1))
          jterm = jterm - 1
          j = j - 2
          dmsnorm = dmsnorm + coef
          fterm = max(fterm, abs(dmsnorm))
          if(abs(coef / dmsnorm) < dec) go to 180
170       continue
180     jsubms = int(log10((fterm / abs(dmsnorm)) + dec))
        if(jsubms < 0) jsubms = 0
        if(jsubms > ndec) jsubms = ndec
        iterm = int(log10(abs(dmsnorm)))
        dmsnorm = dmsnorm * ten ** (-iterm)
        idmse = idmse + iterm
          if(2 * (idmse / 2) /= idmse) then
          idmse = idmse - 1
          dmsnorm = ten * dmsnorm
          end if
        dmlms = sgn / sqrt(dmsnorm)
        idmlmse = -idmse / 2
if (debug) then
#ifndef SWF_PRECISION_MPFR
        if(iopang /= 0) write(50, 190) jn, jsubms
#endif
#ifndef SWF_PRECISION_MPFR
190     format(5x,' Meixner-Schafke normalization converged in ', &
               i6,' terms with ',i2,' digits of subt. error')
#endif
end if
200     continue
        return
        end subroutine
!
!
        subroutine dalt (l, m, cc, ndec, nex, limdr, maxdr, maxmp, ioppsum, &
                         eigval, enrneg, drhor, dneg, idneg, nsdneg, nsdrhor1, &
                         nsdrho)
!
!  purpose:     To calculate d ratios with negative subscripts
!               and d-rho ratios.
!  parameters:
!
!     input:    l       : l
!               m       : m
!               cc      : complex c
!               ndec    : number of decimal digits of precision in
!                         real(knd) arithmetic
!               nex     : maximum exponent in real(knd) arithmetic
!               limdr   : number of ratios of successive d-rho
!                         coefficients calculated
!               maxdr   : dimension of drhor array
!               maxmp   : dimension of enrneg array
!               ioppsum : integer index = 0 if no d rho coefficients
!                         are calculated (psum not needed for r2leg)
!               eigval  : eigenvalue
!
!     output:   enrneg  : array of d coefficient ratios with
!                         negative subscripts
!               drhor   : array of d rho coefficient ratios
!               dneg    : characteristic of the ratio of the d
!                         coefficient with index -2m+ix to the
!                         d coefficient with index ix, where
!                         ix = 0 if l-m is even and ix = 1 if
!                         l-m is odd
!               idneg   : exponent (base 10) of dneg
!               nsdneg  : subtaction error in calculating dneg
!               nsdrhor1: subtraction error in the step calculating
!                         drhor(1) from drhor(2)
!               nsdrho  : subtraction error in calculating drhor(1)
!
    integer :: i, idneg, ii, ioppsum, iterm, ix, j, l, limdr, m
    integer :: maxdr, maxmp, mnsdrho, n, ndec, nex, nfac, nsdneg, nsdrho, nsdrhor1
!
!  real(knd) scalars and arrays
        SW_REAL r, rm, rn, t, ten, teste, testeo, uterm, wterm
        SW_REAL amnsdrho, ansdneg, ansdrho, asub, bsub
!
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, dneg, eigval
        SW_COMPLEX enrneg(maxmp), drhor(maxdr)
        SW_COMPLEX vterm
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** (nfac)
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
!  if l-m is even, ix=0; if l-m is odd, ix=1
        ix = (l - m) - 2 * ((l - m) / 2)
        t = m + m - ix - ix
!
!  calculate ratios of d coefficients with negative subscripts
!
!       enrneg(k) = { d(-2m+2k-2)/d(-2m+2k), l-m even    }
!                   { d(-2m+1+2k-2)/d(-2m+1+2k), l-m odd }
!
        rm = m
          if(m == 0) then
          dneg = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          idneg = 0
          go to 30
          end if
          do 10 i = 1, m + 1
          enrneg(i) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
10        continue
!
!  first calculate enrneg(1)
        n = 2 - 2 * m + ix
        rn = n
        r = n + m + m
        uterm = r * (r - SW_LITERAL(1.0e0_knd,"1.0e0")) / ((rn + r + SW_LITERAL(1.0e0_knd,"1.0e0")) * (rn + r - &
      & SW_LITERAL(1.0e0_knd,"1.0e0")))
        r = n + m - 2
        vterm = (SW_LITERAL(2.0e0_knd,"2.0e0") * r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - &
      & SW_LITERAL(2.0e0_knd,"2.0e0") * rm * rm- &
              SW_LITERAL(1.0e0_knd,"1.0e0")) / ((SW_LITERAL(2.0e0_knd,"2.0e0") * r + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")) * (SW_LITERAL(2.0e0_knd,"2.0e0") * r- &
              SW_LITERAL(1.0e0_knd,"1.0e0"))) - (r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - eigval) / (cc * cc)
!
!       calculations continue up to and including
!       enrneg(k=m) = { d(-2)/d(0), l-m even }
!                     { d(-1)/d(1), l-m odd  }
!
        enrneg(1) = -uterm / vterm
        dneg = enrneg(1)
        idneg = 0
        ansdneg = SW_LITERAL(0.0e0_knd,"0.0e0")
        nsdneg = 0
!
!  backward recursion beginning with enrneg(1) and
!  ending with enrneg(m)
!
          do i = 2, 2 * m - 2, 2
          ii = i - 2 * m + ix
          n = ii + 2
          j = i / 2
          rn = n
          r = n + m + m

          uterm = r * (r - SW_LITERAL(1.0e0_knd,"1.0e0")) / ((rn + r + SW_LITERAL(1.0e0_knd,"1.0e0")) * (rn + r- &
                     SW_LITERAL(1.0e0_knd,"1.0e0")))
          r = n + m - 2

          vterm = (SW_LITERAL(2.0e0_knd,"2.0e0") * r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - &
      & SW_LITERAL(2.0e0_knd,"2.0e0") * rm * rm- &
                SW_LITERAL(1.0e0_knd,"1.0e0")) / ((SW_LITERAL(2.0e0_knd,"2.0e0") * r + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")) * (SW_LITERAL(2.0e0_knd,"2.0e0") * r- &
                SW_LITERAL(1.0e0_knd,"1.0e0"))) - (r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - eigval) / (cc * cc)
          r = n - 4
          wterm = (r + SW_LITERAL(2.0e0_knd,"2.0e0")) * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) / ((r + r + rm + rm+ &
                      SW_LITERAL(3.0e0_knd,"3.0e0")) * (r + r + rm + rm + SW_LITERAL(1.0e0_knd,"1.0e0")))
          enrneg(j + 1) = -uterm / (wterm * enrneg(j) + vterm)
          dneg = dneg * enrneg(j + 1)
            if(wterm * enrneg(j) * vterm /= &
      & SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0,"0.0e0"),knd)) &
               then
            asub = log10(abs(vterm / (vterm+ &
                             wterm * enrneg(j))))
            if(asub > SW_LITERAL(0.0e0_knd,"0.0e0")) ansdneg = ansdneg + asub
            bsub = log10(abs(vterm / (wterm * enrneg(j))))
            if(bsub > SW_LITERAL(0.0e0_knd,"0.0e0")) ansdneg = max(SW_LITERAL(0.0e0_knd,"0.0e0"), ansdneg - bsub)
            if(int(ansdneg) > nsdneg) nsdneg = ansdneg
            end if
            if(abs(dneg) > teste) then
            dneg = dneg * testeo
            idneg = idneg + nfac
            end if
            if(abs(dneg) < testeo) then
            dneg = dneg * teste
            idneg = idneg - nfac
            end if
          end do
          if(nsdneg > ndec) nsdneg = ndec
        iterm = int(log10(abs(dneg)))
        dneg = dneg * (ten ** (-iterm))
        idneg = idneg + iterm
        if(nsdneg > 6 .and. aimag(cc) <= SW_LITERAL(5.0e0_knd,"5.0e0")) nsdneg = nsdneg - 1
!
!  calculate ratios of d rho coefficients
!
!       drhor(k-m) = { d(rho|2k)/d(rh0|2k-2), l-m even  }
!                    { d(rho|2k-1)/d(rho|2k-3), l-m odd }
!
30   if(ioppsum == 0) go to 60
          ansdrho = SW_LITERAL(0.0e0_knd,"0.0e0")
          amnsdrho = SW_LITERAL(0.0e0_knd,"0.0e0")
          nsdrho = 0
          mnsdrho = 0
          do 40 i = 1, limdr
          drhor(i) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
40        continue
          do 50 i = 2 * limdr, 6,-2
          n = 4 - i + ix - m - m
          ii = (i - 2) / 2
          rn = n
          r = n + m + m
          uterm = r * (r - SW_LITERAL(1.0e0_knd,"1.0e0")) / ((rn + r + SW_LITERAL(1.0e0_knd,"1.0e0")) * (rn + r &
      & - SW_LITERAL(1.0e0_knd,"1.0e0")))
          r = n + m - 2
          vterm = (SW_LITERAL(2.0e0_knd,"2.0e0") * r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - &
      & SW_LITERAL(2.0e0_knd,"2.0e0") * rm * rm- &
                 SW_LITERAL(1.0e0_knd,"1.0e0")) / ((SW_LITERAL(2.0e0_knd,"2.0e0") * r + &
      & SW_LITERAL(3.0e0_knd,"3.0e0")) * (SW_LITERAL(2.0e0_knd,"2.0e0") * r- &
                 SW_LITERAL(1.0e0_knd,"1.0e0"))) - (r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - eigval) / (cc * cc)
          r = n - 4
          wterm = (r + SW_LITERAL(2.0e0_knd,"2.0e0")) * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) / ((r + r + rm + rm &
      & + SW_LITERAL(3.0e0_knd,"3.0e0"))* &
                (r + r + rm + rm + SW_LITERAL(1.0e0_knd,"1.0e0")))
          drhor(ii) = -uterm / (wterm * drhor(ii + 1) + vterm)
            if(wterm * drhor(ii + 1) * vterm /= &
      & SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0,"0.0e0"),knd)) &
               then
            asub = log10(abs(vterm / (vterm + wterm * drhor(ii + 1))))
            if(asub > SW_LITERAL(0.0e0_knd,"0.0e0")) ansdrho = ansdrho + asub
            bsub = log10(abs(vterm / (wterm * drhor(ii + 1))))
            if(bsub > SW_LITERAL(0.0e0_knd,"0.0e0")) ansdrho = max(SW_LITERAL(0.0e0_knd,"0.0e0"), ansdrho - bsub)
            if(ansdrho > amnsdrho) amnsdrho = ansdrho
            end if
50        continue
        n = -2 * m + ix
        r = n + m - 2
        vterm = (SW_LITERAL(2.0e0_knd,"2.0e0") * r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - &
      & SW_LITERAL(2.0e0_knd,"2.0e0") * rm * rm - SW_LITERAL(1.0e0_knd,"1.0e0"))/ &
              ((SW_LITERAL(2.0e0_knd,"2.0e0") * r + SW_LITERAL(3.0e0_knd,"3.0e0")) * &
      & (SW_LITERAL(2.0e0_knd,"2.0e0") * r - SW_LITERAL(1.0e0_knd,"1.0e0")))- &
              (r * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) - eigval) / (cc * cc)
        r = n - 4
        wterm = (r + SW_LITERAL(2.0e0_knd,"2.0e0")) * (r + SW_LITERAL(1.0e0_knd,"1.0e0")) / ((r + r + rm + rm + &
      & SW_LITERAL(3.0e0_knd,"3.0e0"))* &
              (r + r + rm + rm + SW_LITERAL(1.0e0_knd,"1.0e0")))
!
!       the final value of ii is 1;
!       drhor(1) has a special value:
!       drhor(1) = { d(rho|2m+2)/d(-2m), l-m even  }
!                  { d(rho|2m+1)/d(-2m+1), l-m odd }
!
        drhor(1) = SW_LITERAL(1.0e0_knd,"1.0e0") / ((t - SW_LITERAL(1.0e0_knd,"1.0e0")) * (t + &
      & SW_LITERAL(1.0e0_knd,"1.0e0"))* &
                 (wterm * drhor(2) + vterm))
          if(wterm * drhor(2) * vterm /= &
      & SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0,"0.0e0"),knd)) &
               then
          asub = log10(abs(vterm / (vterm + wterm * drhor(2))))
          if(asub > SW_LITERAL(0.0e0_knd,"0.0e0")) ansdrho = ansdrho + asub
          bsub = log10(abs(vterm / (wterm * drhor(2))))
          if(bsub > SW_LITERAL(0.0e0_knd,"0.0e0")) ansdrho = max(SW_LITERAL(0.0e0_knd,"0.0e0"), ansdrho - bsub)
          if(ansdrho > amnsdrho) amnsdrho = ansdrho
          end if
        nsdrho = int(amnsdrho) + 1
        nsdrhor1 = asub
        if(nsdrhor1 < 0) nsdrhor1 = 0
        if(ix == 1) drhor(1) = -drhor(1)
60      continue
        return
        end subroutine
!
!
    subroutine gauss (n, ndec, x, w)
!
!  purpose:     To evaluate the coordinates and weighting factors
!               for an nth order Gaussian quadrature
!
!  parameters:
!
!     input:    n   : order of quadrature
!               ndec: precision for real(knd)
!
!     output:   x   : coordinate values for quadrature
!               w   : weighting factors
!
    integer :: i, imax, j, k, n, ndec
!
!  real(knd) scalars and arrays
        SW_REAL delta, der, pi, ri, s, t, ten, test, u, v, z
        SW_REAL x(n), w(n)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        test = ten ** (-ndec)
        imax = (n + 1) / 2
        pi = acos(-SW_LITERAL(1.0_knd,"1.0"))
          do 40 i = 1, imax
          ri = i
      z = cos(pi * (ri - SW_LITERAL(0.25e0_knd,"0.25e0")) / (n + SW_LITERAL(0.5e0_knd,"0.5e0")))
            do 20 j = 1, 30
            u = SW_LITERAL(0.0e0_knd,"0.0e0")
        v = SW_LITERAL(1.0e0_knd,"1.0e0")
          do 10 k = 1, n
          t = u
              u = v
          v = ((k + k - 1) * z * u - (k - 1) * t) / k
10            continue
            s = z * z - SW_LITERAL(1.0e0_knd,"1.0e0")
        der = n * (z * v - u) / s
        delta = -v / der - SW_LITERAL(0.5e0_knd,"0.5e0") * v * v * ((n * n * s - n * z * z - n) * v+ &
                  SW_LITERAL(2.0e0_knd,"2.0e0") * n * z * u) / (der * der * der * s * s)
            z = z + delta
        if(abs(delta / z) < test) go to 30
20          continue
30        continue
      x(i) = -z
      x(n + 1 - i) = z
      w(i) = SW_LITERAL(2.0e0_knd,"2.0e0") / ((SW_LITERAL(1.0e0_knd,"1.0e0") - z * z) * der * der)
      w(n + 1 - i) = w(i)
40    continue
    return
    end subroutine
!
!
        subroutine pleg (m, lim, maxp, limcsav, iopd, ndec, nex, barg, narg, &
                         maxt, pr, pdr, pdnorm, ipdnorm, pnorm, ipnorm, alpha, &
                         beta, gamma, coefa, coefb, coefc, coefd, coefe)
!
!  purpose:     To calculate ratios of successive associated Legendre
!               functions of the first kind for given arguments barg.
!               to calculate corresponding ratios of their first
!               derivatives. To calculate the characteristics and
!               exponents of both the Legendre functions of the first
!               kind and their first derivatives.
!
!  parameters:
!
!     input:    m      : m
!               lim    : two less than the number of associated Legendre
!                        function ratios calculated for given arguments
!               maxp   : dimension of alpha, beta, gamma, coefa, coefb,
!                        coefc, coefd, and coefe arrays and second
!                        dimension of pr and pdr arrays
!               limcsav: integer equal to the number of coefficients in
!                        each of the arrays alpha, beta, gamma, coefa,
!                        coefb, coefc, coefd, and coefe arrays that
!                        have already been calculated in earlier calls
!                        to pleg for this value of m and will not be
!                        calculated again. [Note that the minimum
!                        array index for the coefficients is 3 and
!                        the maximum array index is limcsav+2]
!               iopd   : integer that is set = 0 if derivatives of
!                        Legendre functions (i.e., their ratios)
!                        are not required when iopang = 1 and the
!                        first derivatives of the angular functions
!                        are not requested.
!                        iopd is set = 1 when iopang = 2 and pleg is
!                        also being used to obtain ratios of first
!                        derivatives of Legendre functions for use in
!                        computing the first derivatives of the angular
!                        functions.
!                        iopd is set = 2 when pleg is being used to
!                        compute ratios of Legendre functions for use in
!                        the calculation of the denominator term used in
!                        calculating the radial functions of the second
!                        kind and their first derivatives in r2eta. Also
!                        used in r1eta in the same way when calculating
!                        radial functions of the first kind and their
!                        first derivatives.
!                        iopd is set = 3 when pleg is being used to
!                        compute ratios of both the Legendre functions
!                        and their first derivatives for use in the
!                        calculation of the numerator terms used
!                        in r2eta to calculate the radial functions of
!                        the second kind and their first deriatives. Also
!                        used in r1eta in the same way when calculating
!                        radial functions of the first kind and their
!                        first derivatives.
!                        iopd is set = 4 when pleg is being used to
!                        compute ratios of both the Legendre functions
!                        and their first derivatives for use is the
!                        calculation of r2 and r2d in r2leg.
!               ndec   : number of decimal digits in real(knd)
!                        arithmetic
!               nex    : maximum exponent for real(knd) arithmetic
!               barg   : array of narg values of eta for which Legendre
!                        functions are to be calculated
!               narg   : number of specified values of eta in barg array
!               maxt   : dimension of barg array
!
!     output:   pr     : array of ratios of successive first kind
!                        associated Legendre functions of the same
!                        parity
!               pdr    : array of ratios of successive derivatives of
!                        first kind associated Legendre functions of
!                        the same parity
!               pdnorm : array of characteristics of the first
!                        derivatives of associated Legendre functions
!                        of the first kind of order m and degree m
!               ipdnorm: array of exponents of the first derivatives
!                        of associated Legendre functions of the first
!                        kind of order m and degree m
!               pnorm  : array of characteristics of the associated
!                        Legendre functions of the first kind of order m
!                        and degree m
!               ipnorm : array of exponents of the associated Legendre
!                        functions of the first kind of order m and
!                        degree m
!
!     input/output:
!               alpha  : array of coefficients in the recursion
!                        formula for the associated Legendre functions
!               beta   : array of coefficients in the recursion
!                        formula for the associated Legendre functions
!               gamma  : array of coefficients in the recursion
!                        formula for the associated Legendre functions
!               coefa  : array of coefficients in the expression
!                        relating the derivative ratios pdr to the
!                        function ratios pr
!               coefb  : array of coefficients in the expression
!                        relating the derivative ratios pdr to the
!                        function ratios pr
!               coefc  : array of coefficients in the expression
!                        relating the derivative ratios pdr to the
!                        function ratios pr
!               coefd  : array of coefficients in the expression
!                        relating the derivative ratios pdr to the
!                        function ratios pr
!               coefe  : array of coefficients in the expression
!                        relating the derivative ratios pdr to the
!                        function ratios pr
!
    integer :: iopd, iterm, j, jdelta, jlow, jm, jterm, k, lim, limcsav
    integer :: m, m2, m2m1, maxp, maxt, mm1, mm2, msqp1, n, n2
    integer :: n2m1, n2p1, n2p3, narg, ndec, nex, nfac, nmmm1, nmmm2, npm
    integer :: npmm1, npmp1, npmp2
!
!  real(knd) scalars and arrays
        SW_REAL adec, ajterm, am2p1, anden1, anden2, an2tnp1, bargs, coef, &
                  den, rm, rm2, temp1, temp2, temp3, ten, term, teste, testeo, &
                  ta, tb, tc, t1, t2, t3
        SW_REAL alpha(maxp), barg(maxt), beta(maxp), coefa(maxp), &
                  coefb(maxp), coefc(maxp), coefd(maxp), coefe(maxp), &
                  gamma(maxp), pdnorm(maxt), pdr(maxt, maxp), pdr1(maxp), &
                  pr(maxt, maxp), pnorm(maxt)
!
!  integer array
        integer ipdnorm(maxt), ipnorm(maxt)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        adec = ten ** (-ndec + 2)
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** nfac
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        rm = m
        rm2 = m * m
        am2p1 = m + m + 1
        m2 = m + m
        m2m1 = m2 - 1
        mm1 = m - 1
        mm2 = m - 2
        msqp1 = 2 * m * m + 1
        coef = SW_LITERAL(1.0e0_knd,"1.0e0")
        if(iopd == 4) coef = -SW_LITERAL(1.0e0_knd,"1.0e0")
!
!  calculate the coefficients alpha(j), beta(j), and gamma(j) for
!  the three term recursion relating the Legendre function ratios
!
!              m                m
!   pr(k,j) = P    (barg(k)) / P  (barg(k))
!              m+j-1            m+j-3
!
!  and calculate the coefficients coefa(j), coefb(j), coefc(j),
!  coefd(j), and coefe(j) in the expression used to calculate
!  ratios of Legendre function derivatives
!
!               m                 m
!   pdr(k,j) = P'    (barg(k)) / P'  (barg(k))
!               m+j-1             m+j-3
!
!  Note that pr(k,1) and pr(k,2) are not ratios but actually equal to
!   m      m                                              m       m
!  P  and P   . Also, pdr(k,1) and pdr(k,2) are equal to P'  and P' .
!   m      m+1                                            m       m+1
!
        if(limcsav < lim) call pleg_coefficients(m,limcsav+3,lim+2,maxp,alpha,beta,gamma, &
          coefa,coefb,coefc,coefd,coefe)
        term = SW_LITERAL(1.0e0_knd,"1.0e0")
        iterm = 0
        if(m < 2) go to 30
          do jm = 2, m
          term = (jm + jm - 1) * term
            if(term > teste) then
            term = term * testeo
            iterm = iterm + nfac
            end if
          end do
        jterm = int(log10(term))
        term = term * (ten ** (-jterm))
        iterm = iterm + jterm
30      continue
!
!   calculate the ratios of successive Legendre functions of the same
!   parity using the three term recursion relationship
!
!   pr(k,j) = coef*alpha(j)*barg(k)*barg(k) + beta(j) +
!             gamma(j)/pr(k,j-2)
!
!   where coef = -1 when computing functions for r2leg, = +1 otherwise
!
          do 140 k = 1, narg
          pnorm(k) = term
          ipnorm(k) = iterm
          pdnorm(k) = term
          ipdnorm(k) = iterm
          pdr(k,1:lim+2) = SW_LITERAL(0.0e0_knd,"0.0e0")
!
!   define the first two ratios equal to unity and (2m+1)*barg(k)
          pr(k, 1) = SW_LITERAL(1.0e0_knd,"1.0e0")
          pr(k, 2) = am2p1 * barg(k)
          jdelta = 1
          if(abs(barg(k)) < adec) jdelta = 2
          bargs = barg(k) * barg(k)
            do 40 j = 3, lim + 2, jdelta
            pr(k, j) = coef * alpha(j) * bargs + beta(j) + (gamma(j) / pr(k, j - 2))
40          continue
!
!   calculate the corresponding ratios of first derviatives of
!   successive Legendre functions of the same parity using the
!   following relationship (except for (1) eta equal to zero or unity,
!   where special expressions are used and (2) when the magnitude of the
!   argument barg is <= 0.1 or abs(coef*(m+1)*barg*barg - 1) < 0.01, where
!   recursion on the ratios of successive first derivatives of the same
!   parity is used instead)
!
!              (coefa(j)+coef*coefb(j)*barg(k)*barg(k))*pr(k,j)+coefc(j)
!   pdr(k,j) = ----------------------------------------------------
!                  pr(k,j)+coef*coefd(j)+coef*coefe(j)*barg(k)*barg(k)
!
!   where coef = -1 when computing functions for r2leg, = +1 otherwise
!
          if(iopd == 0 .or. iopd == 2) go to 120
          pdr(k, 1) = SW_LITERAL(1.0e0_knd,"1.0e0")
          pdr(k, 2) = SW_LITERAL(1.0e0_knd,"1.0e0")
          if(abs(barg(k)) >= adec) go to 50
          pdr(k, 2) = am2p1
            do j = 4, lim + 2, 2
            pdr(k, j) = -SW_CONVERT_REAL(m2m1 + j, knd) / (j - 2)
            end do
          go to 140
50    if(abs(abs(barg(k)) - coef) >= adec) go to 70
          if(m == 0) go to 60
          if(m /= 2) go to 130
          pdr(k, 1) = -SW_LITERAL(2.0e0_knd,"2.0e0") * barg(k)
          go to 80
60        temp1 = SW_LITERAL(1.0e0_knd,"1.0e0")
          temp2 = SW_LITERAL(3.0e0_knd,"3.0e0")
          pdr(k, 2) = SW_LITERAL(1.0e0_knd,"1.0e0")
          pdr(k, 3) = SW_LITERAL(3.0e0_knd,"3.0e0") * barg(k)
            do j = 4, lim + 2
            temp3 = temp2 + SW_CONVERT_REAL(j - 1, knd)
            pdr(k, j) = temp3 / temp1
            temp1 = temp2
            temp2 = temp3
            end do
          go to 140
70    if(m /= 0) go to 80
          pdr(k, 1) = SW_LITERAL(1.0e0_knd,"1.0e0")
          pdr(k, 2) = SW_LITERAL(1.0e0_knd,"1.0e0")
          pdr(k, 3) = SW_LITERAL(3.0e0_knd,"3.0e0") * barg(k)
          jlow = 4
          go to 90
80        pdr(k, 2) = am2p1 * (coef * (rm + SW_LITERAL(1.0e0_knd,"1.0e0")) * bargs - SW_LITERAL(1.0e0_knd,"1.0e0"))/ &
                   (rm * barg(k))
          if(pdr(k, 2) == SW_LITERAL(0.0e0_knd,"0.0e0")) pdr(k, 2) = ten ** (-ndec)
          jlow = 3
          if(abs(coef * (rm + SW_LITERAL(1.0e0_knd,"1.0e0")) * bargs - SW_LITERAL(1.0e0_knd,"1.0e0")) < &
      & SW_LITERAL(0.01e0_knd,"0.01e0")) go to 110
90        continue
          if(abs(barg(k)) <= SW_LITERAL(0.1e0_knd,"0.1e0")) go to 110
            do 100 j = jlow, lim + 2
            den = (pr(k, j) + coefd(j) + coef * coefe(j) * bargs)
            if(den == SW_LITERAL(0.0e0_knd,"0.0e0")) den = ten ** (-ndec)
            pdr(k, j) = ((coefa(j) + coef * coefb(j) * bargs) * pr(k, j)+ &
                     coefc(j)) / den
            if(iopd == 3 .and. abs(pdr(k, j)) < SW_LITERAL(1.0e-5_knd,"1.0e-5")) go to 110
100        continue
         go to 120
110      continue
         if(m /= 0) pdr1(1) = pdr(k, 2)
         if(m == 0) pdr1(2) = pdr(k, 3)
           do j = jlow - 1, lim + 1
           n = j + m - 1
           t3 = coef
           if(coef == -SW_LITERAL(1.0e0_knd,"1.0e0") .and. 2 * (j / 2) == j) t3 = SW_LITERAL(1.0e0_knd,"1.0e0")
           t1 = coef * bargs - SW_LITERAL(1.0e0_knd,"1.0e0")
           t2 = (n * n * t1 + rm2)
           ta = j * t2
           tb = (n + n + 1) * t3 * barg(k) * (t2 + n * t1)
           tc = -(n + m) * (t2 + (n + n + 1) * t1)
           pdr1(j) = (tb + tc / pdr1(j - 1)) / ta
           end do
           do j = jlow, lim + 2
           pdr(k, j) = pdr1(j - 2) * pdr1(j - 1)
           end do
120       continue
          if(m == 0 .or. iopd == 2 .or. iopd == 3 .or. iopd == 4) go to 140
          if(abs(abs(barg(k)) - SW_LITERAL(1.0e0_knd,"1.0e0")) < adec) go to 130
          ajterm = rm * log10((SW_LITERAL(1.0e0_knd,"1.0e0") - abs(barg(k))) * (SW_LITERAL(1.0e0_knd,"1.0e0") + &
      & abs(barg(k)))) / SW_LITERAL(2.0e0_knd,"2.0e0")
          jterm = int(ajterm)
          ipnorm(k) = ipnorm(k) + jterm
          pnorm(k) = pnorm(k) * (ten ** (ajterm - SW_CONVERT_REAL(jterm, knd)))
          if(iopd == 0) go to 140
          ajterm = log10(rm * abs(barg(k))) + (rm - SW_LITERAL(2.0e0_knd,"2.0e0"))* &
                 log10((SW_LITERAL(1.0e0_knd,"1.0e0") - abs(barg(k))) * (SW_LITERAL(1.0e0_knd,"1.0e0") + &
      & abs(barg(k)))) / SW_LITERAL(2.0e0_knd,"2.0e0")
          jterm = int(ajterm)
          ipdnorm(k) = ipdnorm(k) + jterm
          pdnorm(k) = -pdnorm(k) * (ten ** (ajterm - SW_CONVERT_REAL(jterm, knd)))
          if(barg(k) < SW_LITERAL(0.0e0_knd,"0.0e0")) pdnorm(k) = -pdnorm(k)
          go to 140
130       pnorm(k) = SW_LITERAL(0.0e0_knd,"0.0e0")
          ipnorm(k) = 0
          if(m /= 2) pdnorm(k) = SW_LITERAL(0.0e0_knd,"0.0e0")
          if(m /= 2) ipdnorm(k) = 0
140       continue
        return
        end subroutine
!
!
        subroutine qleg (m, lnum, limq, maxmp, maxq, x, ndec, nex, iflagl1, qdr, &
                         qdqr, qdm1, iqdm1, qdl, iqdl, qr, qm1, iqm1, ql, iql, &
                         termpq, itermpq, qr1, qdr1, qm0, qdm0)
!
!  purpose:     To calculate ratios of successive associated Legendre
!               functions of the second kind for given c,x, and m.
!               to calculate corresponding ratios of their first
!               derivatives. To calculate the characteristics and
!               exponents of both the Legendre functions of the second
!               kind and their first derivatives.
!
!  parameters:
!
!     input:    m      : m
!               lnum   : number of l values desired (=lmax+1);
!                        also equal to the dimension of the arrays
!                        ql, iql, qdl, and iqdl
!               limq   : the number of associated Legendre function
!                        ratios calculated for given m,lnum,c,ndec,
!                        and x
!               maxmp  : dimension of qdqr array
!               maxq   : dimension of qr and qdr arrays
!               x      : radial coordinate x
!               ndec   : number of decimal digits in real(knd)
!                        arithmetic
!               nex    : maximum exponend in real(knd) arithmetic
!               iflagl1: equal to 1 if Legendre function ratios
!                        used in subroutine r2leg1 will be computed,
!                        equal to zero otherwise
!     output:   qdr    : array of ratios of derivatives of successive
!                        associated Legendre functions of the second
!                        kind
!               qdqr   : array of ratios of derivatives of associated
!                        Legendre functions of the second kind to the
!                        corresponding Legendre function for degrees
!                        from -m to m-1
!               qdm1   : characteristic of the first derivative of
!                        the associated Legendre function of the second
!                        kind with order m and degree m-1, scaled by
!                                       -m/2
!                        (2m-1)!!(x*x+1)
!               iqdm1  : exponent corresponding to qdm1
!               qdl    : array of characteristics of the first
!                        derivatives of the associated Legendre
!                        functions of the second kind with order m
!                        and degrees from m to m+lnum-1, scaled by
!                                       -m/2
!                        (2m-1)!!(x*x+1)
!               iqdl   : array of exponents corresponding to qdl
!               qr     : array of ratios of successive associated
!                        Legendre functions of the second kind
!               qm1    : characteristic of the associated Legendre
!                        function of the second kind with order m
!                                                                 -m/2
!                        and degree m-1, scaled by (2m-1)!!(x*x+1)
!               iqm1   : exponent corresponding to qm1
!               ql     : array of characteristics of the associated
!                        Legendre function of the second kind with
!                        order m and degrees from m to m+lnum-1
!                                                 -m/2
!                        scaled by (2m-1)!!(x*x+1)
!               iql    : array of exponents corresponding to ql
!               termpq : characteristic of the relative size of the
!                        maximum terms in the positive degree q series
!                        and the p series used to calculate r2 and r2d
!                        in subroutine r2leg
!               itermpq: exponent corresponding to termpq
!               qr1    : array of ratios of successive associated
!                        Legendre functions of the second kind
!                        reindexed for use in the Baber and Hasse
!                        expansion
!               qdr1   : array of ratios of derivatives of successive
!                        associated Legendre functions of the second
!                        kind reindexed for use in the Baber and Hasse
!                        expansion
!               qm0    : characteristic of the associated Legendre
!                        function of the second kind with order m
!                                                                 -m/2
!                        and degree 0, scaled by (2m-1)!!(x*x+1)
!               qdm0   : characteristic of the first derivative of
!                        the associated Legendre function of the second
!                        kind with order m and degree 0, scaled by
!                                       -m/2
!                        (2m-1)!!(x*x+1)
!
    integer :: iflag, iflagl1, iqdm1, iqlterm, iqm1, iterm, itermpq, ixfac, j, jl
    integer :: jm, jn, jterm, limm, limq, lnum, m, m2m1, maxmp, maxq
    integer :: mxqr, ndec, nex, nfac
!
!  real(knd) scalars and arrays
        SW_REAL ajm, dec, qdm1, qlow, qlow0, qlow1, qmid, qmid0, qmid1, qm1, &
                  qupp, qupp0, qupp1, q00, q0m, q1m, q11, qmmm1, rin, rin1, &
                  rin2, rin3, rin4, rm, rmsq, ten, term, termpq, teste, testeo, &
                  tjm, tm, tmr, x, xang, xfac, xc, x1d, xsqr
        SW_REAL qdl(lnum), qdr(maxq), ql(lnum), qr(maxq), qdqr(maxmp)
        SW_REAL qr1(maxq), qdr1(maxq), qdm0, qm0
!
!  integer arrays
        integer iqdl(lnum), iql(lnum)
!
!  Note that the factor i involved in these functions is suppressed
!  and taken into account in calculations in the subroutine r2leg
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        dec = ten ** (-ndec)
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** (nfac)
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        rm = m
        rmsq = rm * rm
        tm = rm + rm
        tmr = tm / (tm + SW_LITERAL(1.0e0_knd,"1.0e0"))
        x1d = x * x + SW_LITERAL(1.0e0_knd,"1.0e0")
        xsqr = sqrt(x1d)
        xang = asin(x / xsqr)
        q00 = -atan(SW_LITERAL(1.0e0_knd,"1.0e0") / x)
        if(m == 0) qm0 = q00
        iflag = 0
        if(x < SW_LITERAL(0.001e0_knd,"0.001e0")) iflag = 1
!
!                m
!  For x < 0.1: Q   is calculated by forward recursion in m starting
!                m
!                   0       1
!  with values for Q   and Q  obtained from closed form expressions,
!                   0       1
!                           -m/2
!  scaled by (2m-1)!!(x*x+1).    For x >= 0.1: It is calculated using
!                                                n     n-1      n-2
!  forward recursion on the expression relating Q  to Q    and Q  .
!                                                m     m        m
!                          0
!  The starting value for Q  is obtained by reverse recursion on
!                          m
!                           0     0        0
!  the expression relating Q  to Q    and Q    and normalizing the
!                           n     n+1      n+2
!                                    0                  1
!  result using the known value for Q  . Similarly for Q  .
!                                    0                  m
!
        iqlterm = 0
        if(m /= 0) go to 10
        ql(1) = q00
        qr(1) = x + SW_LITERAL(1.0e0_knd,"1.0e0") / q00
        go to 30
10      q11 = -x1d * q00 - x
        if(m /= 1) go to 20
        ql(1) = q11
        qr(3) = SW_LITERAL(3.0e0_knd,"3.0e0") * x - SW_LITERAL(2.0e0_knd,"2.0e0") / q11
        go to 30
20      continue
        if(x >= SW_LITERAL(0.1e0_knd,"0.1e0")) go to 25
        qlow = q00
        qupp = q11
        if(iflag == 1) qmmm1 = SW_LITERAL(3.0e0_knd,"3.0e0") * x * q11 - SW_LITERAL(2.0e0_knd,"2.0e0")
          do jm = 1, m - 1
          ajm = jm
          tjm = SW_CONVERT_REAL(jm + jm, knd) / SW_CONVERT_REAL(jm + jm + 1, knd)
          ql(1) = (-x1d - tjm) * qupp - tjm * x1d * qlow
            if(iflag == 1) then
            qmmm1 = -((ajm + ajm + 2) / (ajm + ajm + 1)) * x1d * qmmm1 + x * ql(1)
            end if
          qlow = qupp
          qupp = ql(1)
          end do
        if(iflag == 1) qr(m + m + 1) = qmmm1 / ql(1)
        go to 30
25      limm = -int(ndec / (log10(xsqr - x)))
        qupp0 = SW_LITERAL(0.0e0_knd,"0.0e0")
        qmid0 = SW_LITERAL(1.0e0_knd,"1.0e0")
        qupp1 = SW_LITERAL(0.0e0_knd,"0.0e0")
        qmid1 = SW_LITERAL(1.0e0_knd,"1.0e0")
          do jn = limm + m, m,-1
          rin1 = jn + 1
          rin2 = jn + 2
          rin3 = jn + jn + 3
          if(2 * (jn / 2) /= jn) rin3 = -rin3
          qlow0 = (rin3 * x * qmid0 - rin2 * qupp0) / rin1
          qlow1 = (rin3 * x * qmid1 - rin1 * qupp1) / rin2
          qupp0 = qmid0
          qupp1 = qmid1
          qmid0 = qlow0
          qmid1 = qlow1
          end do
        q0m = qlow0
        q1m = qlow1
        iqlterm = 0
          do jn = m - 1, 1,-1
          rin1 = jn + 1
          rin2 = jn + 2
          rin3 = jn + jn + 3
          if(2 * (jn / 2) /= jn) rin3 = -rin3
          qlow0 = (rin3 * x * qmid0 - rin2 * qupp0) / rin1
          qlow1 = (rin3 * x * qmid1 - rin1 * qupp1) / rin2
            if(abs(qlow0) > teste) then
            qlow0 = qlow0 * testeo
            qlow1 = qlow1 * testeo
            qmid0 = qmid0 * testeo
            qmid1 = qmid1 * testeo
            iqlterm = iqlterm + nfac
            end if
          qupp0 = qmid0
          qupp1 = qmid1
          qmid0 = qlow0
          qmid1 = qlow1
          end do
        rin3 = qlow0
        qlow0 = SW_LITERAL(3.0e0_knd,"3.0e0") * x * qmid0 - SW_LITERAL(2.0e0_knd,"2.0e0") * qupp0
        q1m = (q11 / qlow1) * q1m
        q0m = (q00 / qlow0) * q0m
        qlow = q0m
        qmid = q1m
          do j = 1, m - 1
          rin1 = j + j
          rin2 = j + j + 1
          rin3 = (m + j) * (m - j + 1)
          rin4 = (j + j + 1) * (j + j - 1)
          qupp = -(rin1 * x / rin2) * qmid + (rin3 * x1d / rin4) * qlow
          qlow = qmid
          qmid = qupp
          end do
          if(2 * (m / 4) /= (m / 2)) qupp = -qupp
          ql(1) = qupp
30      iql(1) = int(log10(abs(ql(1))))
        ql(1) = ql(1) * (ten ** (-iql(1)))
        iql(1) = iql(1) - iqlterm
!
!                        m    m
!  the ratios qr(k+m) = Q  / Q    , k=m+limq to k=m+1 are calculated
!                        k    k-1
!
!  for x > 0.001 using backward recursion from qr(mxqr+2m) =
!
!   m        m
!  Q      / Q       = x - sqrt(x*x+1), where the last quantity
!   mxqr+m   mxqr+m-1
!
!  is the asymptotic limit of the ratio as mxqr approaches infinity.
!  Otherwise the ratios are calculated using forward recursion from
!  the ratio qr(m+m+1)
!
        if(iflag == 1) go to 40
        mxqr = limq - int(ndec / (log10(xsqr - x)))
        if(mxqr < 2 * limq) mxqr = 2 * limq
        qupp = x - xsqr
          do jn = mxqr + m, limq + m + 1,-1
          rin = jn
          qlow = -(rin + rm - SW_LITERAL(1.0e0_knd,"1.0e0")) / (x * (rin + rin - SW_LITERAL(1.0e0_knd,"1.0e0")) &
               -(rin - rm) * qupp)
          qupp = qlow
          end do
        qr(limq + m + m) = qupp
          do jn = limq + m, m + 2,-1
          rin = jn
          qr(jn + m - 1) = -(rin + rm - SW_LITERAL(1.0e0_knd,"1.0e0")) / (x * (rin + rin - &
      & SW_LITERAL(1.0e0_knd,"1.0e0")) &
                     -(rin - rm) * qr(jn + m))
          end do
        go to 50
40      continue
          do jn = m + 2, limq + m
          rin = jn
          qr(jn + m) = ((rin + rin - SW_LITERAL(1.0e0_knd,"1.0e0")) * x + (rin + rm - SW_LITERAL(1.0e0_knd,"1.0e0"))/ &
                   qr(jn + m - 1)) / (rin - rm)
          end do
50      continue
!
!                              m     m
!  calculate ratios qr(k+m) = Q   / Q   ,k=m-1 to k=-m+1 using
!                              k-1   k
!
!                                       m      m
!  backward recursion from qr(m+m-1) = Q    / Q     = x
!                                       m-2    m-1
!
        if(m == 0) go to 120
        qr(m + m - 1) = x
        if(m == 1) go to 70
          do 60 jn = m - 1, 2 - m,-1
          rin = jn
          qr(jn + m - 1) = (x * (rin + rin - SW_LITERAL(1.0e0_knd,"1.0e0")) &
                     +((rin - rm) / qr(jn + m))) / (rin + rm - SW_LITERAL(1.0e0_knd,"1.0e0"))
          if(qr(jn + m - 1) == SW_LITERAL(0.0e0_knd,"0.0e0")) qr(jn + m - 1) = dec
60        continue
70      continue
!
!                  m
!  calculation of Q    , m > 0 by forward division of qr ratios
!                  m-1
!
!                 m
!  starting with Q  calculated from its closed form expression.
!                 0
!
          if(2 * (m / 2) == m) then
          qm1 = sin(rm * xang)
          qm0 = qm1
          qdm0 = rm * cos(rm * xang) / x1d
          else
          qm1 = cos(rm * xang)
          qm0 = qm1
          qdm0 = -rm * sin(rm * xang) / x1d
          end if
        xfac = SW_LITERAL(0.5e0_knd,"0.5e0") * rm * log10(x1d)
        ixfac = int(xfac)
        qm1 = qm1 * (ten ** (xfac - ixfac))
        term = SW_LITERAL(1.0e0_knd,"1.0e0")
        iterm = 0
        if(m < 2) go to 90
          do jm = 2, m
          ajm = jm
          term = term * (ajm - SW_LITERAL(1.0e0_knd,"1.0e0")) / (ajm + ajm - SW_LITERAL(1.0e0_knd,"1.0e0"))
            if(term < testeo) then
            term = term * teste
            iterm = iterm - nfac
            end if
          end do
90      qm1 = qm1 * term
        jterm = int(log10(abs(qm1)))
        qm1 = qm1 * ten ** (-jterm)
        iqm1 = ixfac + iterm + jterm
          if(2 * (m / 2) == m) then
          if(2 * (m / 4) /= m / 2) qm1 = -qm1
          else
          if(2 * ((m - 1) / 4) /= (m - 1) / 2) qm1 = -qm1
          end if
        if(m < 2) go to 110
          do jm = 1, m - 1
          qm1 = qm1 / qr(jm + m)
            if(abs(qm1) > teste) then
            qm1 = qm1 * testeo
            iqm1 = iqm1 + nfac
            end if
          end do
110     continue
        iterm = int(log10(abs(qm1)))
        qm1 = qm1 * ten ** (-iterm)
        iqm1 = iqm1 + iterm
120     continue
!
!  calculation of ratios of the first derivatives of q with respect
!  to x for degrees >= m using the relationship:
!
!                  m    m      [kx]qr(k+m)+(k+m)
!     qdr(k+m) = Q'  / Q'   =  ----------------- , k=m+1 to k=m+lim
!                  k    k-1    [(k-m)]qr(k+m)-kx
!
!
          do jm = m + 1, m + limq
          ajm = jm
          qdr(jm + m) = (ajm * x * qr(jm + m) + (ajm + rm)) / ((ajm - rm) * qr(jm + m)- &
                     ajm * x)
          end do
!
!                   m                       m
!  calculation of q'    from the value for q
!                   m-1                     m-1
!                       m
!  and calculation of q'   , k=0 to lnum-1, from the value
!                       m+k
!        m
!  for q'
!        m
!
        if(m > 0) go to 140
        qdl(1) = SW_LITERAL(1.0e0_knd,"1.0e0") / x1d
        iqdl(1) = 0
        qdm0 = qdl(1)
        go to 150
140     qdm1 = -rm * x * qm1 / x1d
        iterm = int(log10(abs(qdm1)))
        qdm1 = qdm1 * (ten ** (-iterm))
        iqdm1 = iqm1 + iterm
        qdl(1) = rm * (x * ql(1) - SW_LITERAL(2.0e0_knd,"2.0e0") * qm1 * (ten ** (iqm1 - iql(1)))) / x1d
        iqdl(1) = iql(1)
150     continue
        m2m1 = m + m - 1
          do jl = 2, lnum
          ql(jl) = ql(jl - 1) * qr(m2m1 + jl)
          iql(jl) = iql(jl - 1)
            if(abs(ql(jl)) > teste) then
            ql(jl) = ql(jl) * testeo
            iql(jl) = iql(jl) + nfac
            end if
            if(abs(ql(jl)) < testeo) then
            ql(jl) = ql(jl) * teste
            iql(jl) = iql(jl) - nfac
            end if
          qdl(jl) = qdl(jl - 1) * qdr(m2m1 + jl)
          iqdl(jl) = iqdl(jl - 1)
            if(abs(qdl(jl)) > teste) then
            qdl(jl) = qdl(jl) * testeo
            iqdl(jl) = iqdl(jl) + nfac
            end if
            if(abs(qdl(jl)) < testeo) then
            qdl(jl) = qdl(jl) * teste
            iqdl(jl) = iqdl(jl) - nfac
            end if
          end do
          do jl = 1, lnum
          iterm = int(log10(abs(ql(jl))))
          ql(jl) = ql(jl) * ten ** (-iterm)
          iql(jl) = iql(jl) + iterm
          iterm = int(log10(abs(qdl(jl))))
          qdl(jl) = qdl(jl) * ten ** (-iterm)
          iqdl(jl) = iqdl(jl) + iterm
          end do
        termpq = rm * log10(xsqr)
        itermpq = int(termpq)
        termpq = ten ** (termpq - itermpq)
!
!  Calculation of ratios of the first derivatives of q with respect
!  to x for degrees from 0 to m-1 via backward recursion using a
!  relation developed from the traditional recursion relations.
!  Here
!                 m      m
!     qdr(k+m) = Q'   / Q'  , k=m-1 to k=1
!                 k-1    k
!
!  The backward recursion is started with the value for qdr(m+m-1) =
!  (x*x*(m-1)-1)/(m*x).
!
        if(m == 0) go to 180
        qdr(m + m - 1) = (x * x * (rm - SW_LITERAL(1.0e0_knd,"1.0e0")) - SW_LITERAL(1.0e0_knd,"1.0e0")) / (rm * x)
        if(qdr(m + m - 1) == SW_LITERAL(0.0e0_knd,"0.0e0")) qdr(m + m - 1) = dec
        if(m < 3) go to 180
          do jn = m - 1, 2,-1
          rin = jn
          term = rin * rin * x1d - rmsq
            if(term == SW_LITERAL(0.0e0_knd,"0.0e0")) then
            xc = x * (SW_LITERAL(1.0e0_knd,"1.0e0") + dec)
            term = rin * rin * (xc * xc + SW_LITERAL(1.0e0_knd,"1.0e0")) - rmsq
            end if
          qdr(jn + m - 1) = (x * (jn + jn - 1) * (jn * (jn - 1) * x1d - rmsq)+ &
                      ((jn - m) * ((jn - 1) * (jn - 1) * x1d - rmsq))/ &
                      qdr(jn + m)) / ((jn + m - 1) * term)
          if(qdr(jn + m - 1) == SW_LITERAL(0.0e0_knd,"0.0e0")) qdr(jn + m - 1) = dec
          end do
180     continue
!
!  Calculation of ratios of the first derivative of q with respect
!  to x to the corresponding value for q for degrees from -m to m-1
!  Here
!                  m      m
!     qdqr(k+m) = Q'   / Q   , k=-m+1 to k=m
!                  k-1    k-1
!
!
        if(m == 0) go to 190
        qdqr(1) = ((rm - SW_LITERAL(1.0e0_knd,"1.0e0")) * x + (rm + rm - SW_LITERAL(1.0e0_knd,"1.0e0")) / qr(1)) / x1d
          do jn = 2, m + m
          rin = jn
          qdqr(jn) = (x * (-rm + rin - SW_LITERAL(1.0e0_knd,"1.0e0")) - (rin - SW_LITERAL(1.0e0_knd,"1.0e0")) * &
      & qr(jn - 1))/ &
                    x1d
          end do
190     continue
        if(iflagl1 == 0) go to 200
!
!  Modification of The ratios qr and qdr to obtain those used in the
!  Baber and Hasse expansion.
!                                     m    m
!  The resulting ratios are qr1(k) = Q  / Q    , k=1 to limq
!                                     k    k-1
!                 m    m
!  and qdr1(k) = Q  / Q    , k=1 to limq
!                 k    k-1
!
          do j = 1, limq - m
          qr1(m + j) = qr(m + m + j)
          qdr1(m + j) = qdr(m + m + j)
          end do
          if(m > 1) then
            do j = 1, m - 1
            qr1(j) = -SW_LITERAL(1.0e0_knd,"1.0e0") / qr(m + j)
            qdr1(j) = -SW_LITERAL(1.0e0_knd,"1.0e0") / qdr(m + j)
            end do
          end if
          if(m /= 0) then
          qr1(m) = -(ql(1) / qm1) * (ten ** (iql(1) - iqm1))
          qdr1(m) = -(qdl(1) / qdm1) * (ten ** (iqdl(1) - iqdm1))
          end if
          if(2 * (m / 2) == m) then
          if(2 * (m / 4) /= m / 2) qm0 = -qm0
          if(2 * (m / 4) /= m / 2) qdm0 = -qdm0
          else
          if(2 * ((m - 1) / 4) /= (m - 1) / 2) qm0 = -qm0
          if(2 * ((m - 1) / 4) /= (m - 1) / 2) qdm0 = -qdm0
          end if
200     continue
        return
        end subroutine
!
!
       subroutine pint(cc, m, lnum, x, limint, maxint, maxlp, maxmp, lim1max, &
                       ndec, nex, ngqs, ngau, wg, xg, step1, nstep1, step2, &
                       nstep2, step3, nstep3, limi, rpint1, rpint2, pint1, &
                       pint2, pint3, pint4, norme, pnorm, ipnorm, coefme, &
                       coefmo)
!
!  purpose:     To calculate integrals of the product of associated
!               Legendre functions and kernels containing spherical
!               Neumann functions and a window function. Four
!               different kernel functions are involved leading to
!               integrals of four different types. The integrals are
!               calculated using Gaussian quadrature.
!
!  parameters:
!
!     input:    cc     : complex c
!               m      : m
!               lnum   : number of l values desired
!               x      : x
!               limint : number of integrals of each of the four types
!                        required
!               maxint : dimension of the integral arrays
!               maxlp  : dimension of characteristic and exponent
!                        arrays of integrals
!               maxmp  : dimension of the spherical Neumann function
!                        array
!               lim1max: dimension of the spherical Bessel function
!                        array used in computing spherical Neumann
!                        functions
!               ndec   : number of decimal digits in real(knd)
!                        arithmetic
!               nex    : maximum exponent in real(knd) arithmetic
!               ngqs   : total number of steps
!               ngau   : order of Gaussian quadrature for substeps
!               wg     : ngau Gaussian quadrature weighting factors
!               xg     : corresponding Gaussian quadrature arguments
!               step1  : size of step 1
!               nstep1 : number of substeps in step1
!               step2  : size of step 2
!               nstep2 : number of substeps in step2
!               step3  : size of step 3
!               nstep3 : number of substeps in step3
!
!     output:   limi   : highest order of Legendre function for which
!                        integrals are calculated, since higher order
!                        integrals could overflow. series in subroutine
!                        r2int will be limited to order limi
!               rpint1 : array of ratios of successive integrals of
!                        the same parity of the first type (l-m even)
!                        or of the third type (l-m odd)
!               rpint2 : array of ratios of successive integrals of
!                        the same parity of the second type (l-m even)
!                        or of the fourth type (l-m odd)
!               pint1  : array of scaled values for the integrals of
!                        the first type
!               pint2  : array of scaled values for the integrals of
!                        the second type
!               pint3  : array of scaled values for the integrals of
!                        the third type
!               pint4  : array of scaled values for the integrals of
!                        the fourth type
!               norme  : scaling exponent for the spherical Neumann
!                        functions of order m
!               pnorm  : array of characteristics for the scaling
!                        factors used for the associated Legendre
!                        functions
!               ipnorm : array of exponents for the scaling factors
!                        used for the associated Legendre functions
!               coefme : coefficient used to multiply r2 to get one of
!                        the two contributions to r2d when l-m is even
!               coefmo : coefficient used to multiply r2 to get one of
!                        the two contributions to r2d when l-m is odd
!
    integer :: i, iexp, ifac, iflag, il, iterm, iterm1, iterm2, iterm3, j
    integer :: k, lim, lim1, lim1max, limb, limi, limint, ll, lnum, lown
    integer :: m, maxint, maxlp, maxmp, n, ndec, nex, nf2, nfac, ngau
    integer :: ngqs, norm, norme, normy, nstep1, nstep2, nstep3
!
!  real(knd) scalars and arrays
        SW_REAL amo2, an, argb, arn, bn, coef, coefme, coefmo, coefo, dec, &
                  emo2, etai, etaism1, etcoef1, etcoef2, factor, factor2, &
                  f2exp, rm, rn, sargb, step1, step2, step3, substep1, &
                  substep2, substep3, ten, term, tf2, term1, term2, test, &
                  teste, testeo, test1, twom, twomi, x, x2, xsp1, zi, zl, zu
        SW_REAL alpha(maxint), beta(maxint), p(maxint), pnorm(maxlp), &
                  step(ngqs), wg(ngau), xg(ngau)
!
!  complex(knd) scalars and arrays
        SW_COMPLEX arg, cc, coef1, coef2, coef4, darg, darg2, sbes1, sbes2, &
                     sneuna, sneunb, sneunc, sneu1, sneu2, sneu3, ynorm1, &
                     ynorm2, ynorm3
        SW_COMPLEX pint1(maxint), pint2(maxint), pint3(maxint), &
                     pint4(maxint), rpint1(maxint), rpint2(maxint), &
                     sbesf(lim1max)
!
!  integer array
        integer ipnorm(maxlp)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        emo2 = (SW_LITERAL(0.5e0_knd,"0.5e0")) * m
        nfac = nex / 3
        if(2 * (nfac / 2) /= nfac) nfac = nfac - 1
        teste = ten ** (nfac)
        testeo = SW_LITERAL(1.0e0_knd,"1.0e0") / teste
        test1 = ten ** (nex - 10)
        ifac = nex - 30
        factor = ten ** (-ifac)
        test = SW_LITERAL(1.0e0_knd,"1.0e0") / factor
        x2 = x * x
        xsp1 = x2 + SW_LITERAL(1.0e0_knd,"1.0e0")
        dec = ten ** (-ndec - 1)
        rm = m
        amo2 = SW_LITERAL(0.5e0_knd,"0.5e0") * rm
        lim = limint
        limi = lim
        coefme = rm * x / xsp1
        coefmo = (rm * x2 + xsp1) / (x * xsp1)
          substep1 = step1 / nstep1
            do j = 1, nstep1
            step(j) = substep1
            end do
          substep2 = step2 / nstep2
            do j = 1, nstep2
            step(nstep1 + j) = substep2
            end do
          substep3 = step3 / nstep3
            do j = 1, nstep3
            step(nstep1 + nstep2 + j) = substep3
            end do
!
!  calculation of scaling factors for the associated Legendre functions
    pnorm(1) = SW_LITERAL(1.0e0_knd,"1.0e0")
    pnorm(2) = SW_LITERAL(1.0e0_knd,"1.0e0")
    ipnorm(1) = 0
    ipnorm(2) = 0
        if(m == 0) go to 50
          do 40 n = 1, m
          an = n + n
          bn = n + n + 1
          pnorm(1) = pnorm(1) * an
          pnorm(2) = pnorm(2) * bn
          iterm1 = int(log10(pnorm(1)))
          iterm2 = int(log10(pnorm(2)))
          pnorm(1) = pnorm(1) * ten ** (-iterm1)
          pnorm(2) = pnorm(2) * ten ** (-iterm2)
          ipnorm(1) = ipnorm(1) + iterm1
          ipnorm(2) = ipnorm(2) + iterm2
40    continue
50  twom = m + m
        pnorm(3) = pnorm(1) * (twom + 2) / 2
        iterm3 = int(log10(pnorm(3)))
        pnorm(3) = pnorm(3) * ten ** (-iterm3)
        ipnorm(3) = iterm3 + ipnorm(1)
        if(lnum < 4) go to 70
          do 60 il = 4, lnum, 2
          pnorm(il) = pnorm(il - 2) * (twom + il - 1) / (il - 1)
          pnorm(il + 1) = pnorm(il - 1) * (twom + il) / (il)
          iterm1 = log10(pnorm(il))
          iterm2 = log10(pnorm(il + 1))
          ipnorm(il) = ipnorm(il - 2) + iterm1
          ipnorm(il + 1) = ipnorm(il - 1) + iterm2
          pnorm(il) = pnorm(il) * ten ** (-iterm1)
          pnorm(il + 1) = pnorm(il + 1) * ten ** (-iterm2)
60    continue
70  continue
!
!  calculation of the coefficients in the recursion relation used
!  for the scaled associated Legendre functions
    alpha(1) = (twom + SW_LITERAL(1.0e0_knd,"1.0e0")) * pnorm(1) / pnorm(2)
        alpha(1) = alpha(1) * ten ** (ipnorm(1) - ipnorm(2))
        beta(1) = SW_LITERAL(0.0e0_knd,"0.0e0")
        alpha(2) = (twom + SW_LITERAL(3.0e0_knd,"3.0e0")) * pnorm(2) / (pnorm(3) * SW_LITERAL(2.0e0_knd,"2.0e0"))
        alpha(2) = alpha(2) * ten ** (ipnorm(2) - ipnorm(3))
        beta(2) = -(twom + SW_LITERAL(1.0e0_knd,"1.0e0")) / (twom + SW_LITERAL(2.0e0_knd,"2.0e0"))
          do 80 il = 3, lim + 2
          alpha(il) = alpha(il - 2) * (twom + il - 1) * (twom + il + il - 1)* &
          (il - 2) / ((il - 1) * (twom + il) * (twom + il + il - 5))
      beta(il) = -(twom + il - 1) / (twom + il)
80    continue
!
          do 90 il = 1, lim + 1, 2
          pint1(il) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          pint2(il) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          pint3(il + 1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          pint4(il + 1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
90    continue
!
!  calculation of the scaling exponents for the spherical Neumann
!  functions required for the four types of integrals
        twomi = SW_LITERAL(1.0e0_knd,"1.0e0")
        if(m == 0) go to 110
          do 100 n = 1, m
      twomi = twomi * SW_CONVERT_REAL(n + n - 1, knd) / SW_CONVERT_REAL(n + n, knd)
100       continue
110 continue
        arg = cc * sqrt(xsp1)
        darg = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd) / arg
        ynorm1 = -cos(arg) * darg
        ynorm2 = ynorm1 * darg - sin(arg) * darg
        normy = 0
          do 120 n = 3, m + 3
          rn = n + n - 3
          arn = n + n - 1
          ynorm3 = -ynorm1 + darg * rn * ynorm2
            if(abs(ynorm3) > teste) then
            ynorm3 = ynorm3 * testeo
            ynorm2 = ynorm2 * testeo
            normy = normy + nfac
            end if
          ynorm1 = ynorm2
          ynorm2 = ynorm3
120       continue
          iterm = int(log10(abs(ynorm3)))
          normy = normy + iterm
          norme = normy
!
!  Gaussian quadrature integration loops. first dividing integrand
!  into ngqs steps
            do 180 k = 1, ngqs
              if(k == 1) then
              zl = SW_LITERAL(0.0e0_knd,"0.0e0")
              zu = step(1)
              end if
              if(k > 1) then
              zl = zu
              zu = zl + step(k)
              end if
          etcoef1 = (zl + zu) / SW_LITERAL(2.0e0_knd,"2.0e0")
          etcoef2 = step(k) / SW_LITERAL(2.0e0_knd,"2.0e0")
          coef = step(k)
!
!  Gaussian quadrature integration over each step
            do 170 i = 1, ngau
        zi = etcoef1 + xg(i) * etcoef2
            etai = SW_LITERAL(1.0e0_knd,"1.0e0") - zi
            etaism1 = zi * (SW_LITERAL(2.0e0_knd,"2.0e0") - zi)
            argb = x2 + etaism1
            term2 = xsp1 * etaism1 * etaism1 / argb
            term1 = sqrt(term2)
            sargb = sqrt(argb)
            coefo = SW_LITERAL(1.0e0_knd,"1.0e0") / sargb
            arg = cc * sargb
            darg = SW_CONVERT_COMPLEX(SW_LITERAL(1.0e0_knd,"1.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd) / arg
            sneu1 = -cos(arg) * darg
            sneu2 = term1 * darg * (sneu1 - sin(arg))
            norm = ifac
            lown = 3
            limb = 2 * int(abs(SW_CONVERT_REAL(arg)) + abs(aimag(arg)))
            lim1 = 2 * limb + 20
            if(abs(aimag(arg)) < SW_LITERAL(2.0e0_knd,"2.0e0") .or. m < 3) go to 130
            sbesf(lim1) = arg / SW_CONVERT_REAL(lim1 + lim1 + 1, knd)
              do n = lim1 - 1, 1,-1
              rn = SW_CONVERT_REAL(n + n + 1, knd)
              sbesf(n) = SW_LITERAL(1.0e0_knd,"1.0e0") / (rn * darg - sbesf(n + 1))
              end do
            darg2 = darg * darg
            sneuna = sneu1
            sneunb = sneu2 / term1
            sbes1 = sbesf(1) * sin(arg) * darg
            if(limb > m + 2) limb = m + 2
              do n = 2, limb
              sbes2 = sbesf(n) * sbes1
              sneunc = (sbes2 * sneunb - darg2) / sbes1
              sbes1 = sbes2
                if(n /= limb) then
                sneuna = sneunb
                sneunb = sneunc
                end if
              end do
              nf2 = int(SW_CONVERT_REAL(limb - 2, knd) * abs(log10(term1))) / nfac + 1
              f2exp = SW_CONVERT_REAL(limb - 2, knd) / SW_CONVERT_REAL(nf2, knd)
              factor2 = SW_LITERAL(1.0e0_knd,"1.0e0")
              tf2 = term1 ** (f2exp)
                do ll = 1, nf2
                factor2 = factor2 * tf2
                  if(factor2 > teste) then
                  factor2 = factor2 * testeo
                  norm = norm + nfac
                  end if
                  if(factor2 < testeo) then
                  factor2 = factor2 * teste
                  norm = norm - nfac
                  end if
                end do
            sneu1 = sneuna * factor2
            sneu2 = term1 * sneunb * factor2
            sneu3 = term2 * sneunc * factor2
              if(limb == m + 2) then
              go to 150
              else
              sneu1 = sneu2
              sneu2 = sneu3
              lown = limb + 2
              end if
130         continue
              do n = lown, m + 3
              rn = SW_CONVERT_REAL(n + n - 3, knd)
              sneu3 = -term2 * sneu1 + term1 * darg * rn * sneu2
              if(n == m + 3) go to 150
                if(abs(sneu3) > teste) then
                sneu3 = sneu3 * testeo
                sneu2 = sneu2 * testeo
                norm = norm + nfac
                end if
                if(abs(sneu3) < testeo) then
                sneu3 = sneu3 * teste
                sneu2 = sneu2 * teste
                norm = norm - nfac
                end if
              sneu1 = sneu2
              sneu2 = sneu3
140           end do
150         continue
            iterm = int(log10(abs(sneu3)))
            term = ten ** (-iterm)
            sneu3 = sneu3 * term
            sneu2 = sneu2 * term
            sneu1 = sneu1 * term
            norm = norm + iterm
            iexp = -norme + norm
            if(iexp <= -nex + 10 - ifac) go to 160
              if(iexp > -nex + 10) then
              term = ten ** iexp
              sneu3 = sneu3 * term
              sneu2 = sneu2 * term
              sneu1 = sneu1 * term
              coef1 = coef * sneu1 * wg(i)
              coef2 = (coef / term1) * coefo * sneu2 * wg(i)
              coef4 = (coef / term2) * coefo * coefo * etai * sneu3 * wg(i)
              iflag = 0
              else
              term = ten ** (iexp + ifac)
              sneu3 = sneu3 * term
              sneu2 = sneu2 * term
              sneu1 = sneu1 * term
              iflag = 1
              end if
            p(1) = twomi * factor
            p(2) = alpha(1) * etai * p(1)
              if(iflag == 0) then
              pint1(1) = pint1(1) + coef1 * p(1)
              pint2(1) = pint2(1) + coef2 * p(1)
              pint4(2) = pint4(2) + coef4 * p(2)
              end if
              do il = 2, limi, 2
              p(il + 1) = alpha(il) * etai * p(il) + beta(il) * p(il - 1)
              p(il + 2) = alpha(il + 1) * etai * p(il + 1) + beta(il + 1) * p(il)
                if(iflag == 0) then
                pint1(il + 1) = pint1(il + 1) + coef1 * p(il + 1)
                pint2(il + 1) = pint2(il + 1) + coef2 * p(il + 1)
                pint4(il + 2) = pint4(il + 2) + coef4 * p(il + 2)
                  if(abs(SW_CONVERT_REAL(pint1(il + 1))) > test1 .or. &
                     abs(SW_CONVERT_REAL(pint2(il + 1))) > test1 .or. &
                     abs(SW_CONVERT_REAL(pint4(il + 2))) > test1) then
                  limi = il
                  go to 160
                  end if
                  if(abs(aimag(pint1(il + 1))) > test1 .or. &
                     abs(aimag(pint2(il + 1))) > test1 .or. &
                     abs(aimag(pint4(il + 2))) > test1) then
                  limi = il
                  go to 160
                  end if
                end if
                if(abs(p(il + 2)) > test) then
                p(il + 1) = p(il + 1) * factor
                p(il + 2) = p(il + 2) * factor
                  if(iflag == 0) then
                  coef1 = coef1 * test
                  coef2 = coef2 * test
                  coef4 = coef4 * test
                  else
                  coef1 = coef * sneu1 * wg(i)
                  coef2 = (coef / term1) * coefo * sneu2 * wg(i)
                  coef4 = (coef / term2) * coefo * coefo * etai * sneu3 * wg(i)
                  iflag = 0
                  end if
                end if
              end do
160         continue
170         continue
180   continue
190 continue
          do 200 il = 1, limi - 1, 2
          pint3(il + 1) = (pint2(il + 2) - beta(il + 1) * pint2(il)) &
                      /alpha(il + 1)
            if(SW_CONVERT_REAL(pint3(il + 1)) > test1 .or. aimag(pint3(il + 1)) > &
              test1) then
            limi = il
            go to 210
            end if
200   continue
210     continue
if (debug) then
#ifndef SWF_PRECISION_MPFR
        write(40, 220) ngau, substep1, substep2, substep3, limi
#endif
#ifndef SWF_PRECISION_MPFR
220     format(15x,'Gauss quad. order =',i5,'; step sizes = ',f12.10, &
               ', ',f12.10,', 'f12.10,'.',/,15x,'integrals for ',i5, &
               ' lowest order Legendre functions will be used for r2.')
#endif
end if
!
!  calculation of ratios of integrals for ease in compution of r2 and
!  r2d in subroutine r2int
        rpint1(1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        rpint1(2) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        rpint2(1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
        rpint2(2) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          do il = 3, limi, 2
          rpint1(il) = (twom + il - 1) * (pint1(il) / pint1(il - 2)) / (il - 1)
          rpint2(il) = (twom + il - 1) * (pint2(il) / pint2(il - 2)) / (il - 1)
          rpint1(il + 1) = (twom + il) * (pint3(il + 1) / pint3(il - 1)) / il
          rpint2(il + 1) = (twom + il) * (pint4(il + 1) / pint4(il - 1)) / il
          end do
        limi = limi - 1
        return
        end subroutine
!
!
        subroutine sphbes (cc, x, limj, maxj, maxlp, nex, sbesf, sbesdf, sbesn, &
                           ibese, sbesdr)
!
!  purpose:     To calculate ratios of successive first kind spherical
!               Bessel functions of the same parity for given c and x.
!               to calculate corresponding ratios of their first
!               derivatives. To calculate the characteristics and
!               exponents of both the Bessel functions of the first
!               kind and their first derivatives.
!
!  parameters:
!
!     input:    cc     : complex c
!               x      : argument of spherical Bessel functions
!               limj   : the number of spherical Bessel function
!                        ratios calculated for given lnum,c,ndec,
!                        and maximum m desired
!               maxj   : dimension of sbesf vector
!               maxlp  : the number of scale factors that are
!                        calculated
!               nex    : largest exponent for real(knd) arithmetic
!
!     output:   sbesf  : ratios of successive first kind spherical
!                        Bessel functions of the same parity
!               sbesdf : ratios of first derivatives of successive
!                        first kind spherical Bessel functions of the
!                        same parity
!               sbesn  : characteristics for the spherical
!                        Bessel functions
!               ibese  : exponents for the spherical
!                        Bessel functions
!               sbesdr : ratios of first derivatives of spherical Bessel
!                        functions to the corresponding spherical
!                        spherical functions
!
    integer :: iadj, iterm, lim1, limj, maxj, maxlp, n, nex
!
!  real(knd) scalars
        SW_REAL adj, ci, cm, cr, rn, ten, x
!
!  complex(knd) scalars and arrays
        SW_COMPLEX cc, cx, stemp0, stemp1
        SW_COMPLEX sbesdf(maxj), sbesdr(maxlp), sbesf(maxj), &
                     sbesn(maxlp)
!
!  integer array
        integer ibese(maxlp)
!
        ten = SW_LITERAL(10.0e0_knd,"10.0e0")
        cx = cc * x
        ci = aimag(cc)
        cr = SW_CONVERT_REAL(cc)
        cm = abs(cc)
        lim1 = 2 * cm * x + 20
!
!  compute first kind Bessel function ratios
!        sbesf(k)= j(n=k,c*x)/j(n=k-1,c*x)
!        sbesn(k)= (j(n=k-1),c*x))*10.0e0_knd**(-ibese(k))
!
        if(int(abs(cx)) < limj .or. aimag(cc) /= SW_LITERAL(0.0e0_knd,"0.0e0")) go to 20
!
!  for c*x >= limj and aimag(cc) = 0, use forward recursion to
!  get fcn. ratios:
!       j(n+1,c*x)/j(n,c*x)=(2*n+1)/(c*x)-1/(j(n,c*x)/j(n-1,c*x))
!
        stemp0 = sin(cx) / cx
        sbesf(1) = (stemp0 / cx - cos(cx) / cx) / stemp0
          do 10 n = 1, limj - 1
          rn = n + n + 1
          sbesf(n + 1) = (rn / cx) - (SW_LITERAL(1.0e0_knd,"1.0e0") / sbesf(n))
10        continue
        go to 60
20      continue
!
!  for c*x < lim or aimag(cc) unequal to zero, use backward recursion
!  to get fcn. ratios:
!       j(n,c*x)/j(n-1,c*x) = 1/( (2*n+1)/(c*x) - j(n+1,c*x)/j(n,c*x) )
!
        stemp0 = SW_LITERAL(0.0e0_knd,"0.0e0")
        if(lim1 <= limj) go to 40
          do 30 n = lim1, limj,-1
          rn = n + n + 1
          stemp1 = SW_LITERAL(1.0e0_knd,"1.0e0") / (rn / cx - stemp0)
          stemp0 = stemp1
30        continue
40      sbesf(limj) = stemp0
          do 50 n = limj - 1, 1,-1
          rn = n + n + 1
          sbesf(n) = SW_LITERAL(1.0e0_knd,"1.0e0") / (rn / cx - sbesf(n + 1))
50        continue
60      continue
!
!  for all c*x, calculate the amplitude and sign scale
!  factors by forward operation on the Bessel function
!  ratios.
          if(SW_LITERAL(0.43e0_knd,"0.43e0") * x * ci > nex / 3) then
          adj = x * ci / log(SW_LITERAL(10.0e0_knd,"10.0e0"))
          iadj = int(adj)
          sbesn(1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd)* &
                     exp(SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),-SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * &
      & cr * x) / (SW_LITERAL(2.0e0_knd,"2.0e0") * cx)
          sbesn(1) = sbesn(1) * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (adj - iadj))
          iterm = int(log10(abs(sbesn(1))))
          sbesn(1) = sbesn(1) * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (-iterm))
          ibese(1) = iadj + iterm
          sbesn(2) = sbesn(1) / cx + &
      & SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * sbesn(1)
          iterm = log10(abs(sbesn(2)))
          sbesn(2) = sbesn(2) * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (-iterm))
          ibese(2) = ibese(1) + iterm
          else
          stemp0 = sin(cx) / cx
          stemp1 = stemp0 / cx - cos(cx) / cx
          ibese(1) = log10(abs(stemp0))
          sbesn(1) = stemp0 * ten ** (-ibese(1))
          if(abs(sin(cx)) < SW_LITERAL(0.5e0_knd,"0.5e0") .and. abs(cx) > SW_LITERAL(1.0e0_knd,"1.0e0")) &
             go to 70
          sbesn(2) = sbesn(1) * sbesf(1)
          ibese(2) = log10(abs(sbesn(2)))
          sbesn(2) = sbesn(2) * ten ** (-ibese(2))
          ibese(2) = ibese(2) + ibese(1)
          go to 80
70        ibese(2) = log10(abs(stemp1))
          sbesn(2) = stemp1 * ten ** (-ibese(2))
          sbesf(1) = stemp1 / stemp0
80        continue
          end if
           do 90 n = 3, maxlp
          sbesn(n) = sbesn(n - 1) * sbesf(n - 1)
          ibese(n) = log10(abs(sbesn(n)))
          sbesn(n) = sbesn(n) * ten ** (-ibese(n))
          ibese(n) = ibese(n) + ibese(n - 1)
90        continue
!
!  calculate the ratios of the first derivatives of successive
!  Bessel functions using corresponding function ratios
          do 100 n = 1, limj
          rn = n - 1
          sbesdf(n) = (cx - (rn + SW_LITERAL(2.0e0_knd,"2.0e0")) * sbesf(n)) / (rn - cx * sbesf(n))
100       continue
!
!  calculate the ratios of the first derivative to the corresponding
!  spherical Bessel function
          do 110 n = 1, maxlp
          rn = n - 1
          sbesdr(n) = (rn / cx) - sbesf(n)
110       continue
!
!  calculate the ratios of successive functions and derivatives
!  of the same parity
          do 120 n = limj, 2,-1
          sbesf(n) = sbesf(n - 1) * sbesf(n)
          sbesdf(n) = sbesdf(n - 1) * sbesdf(n)
120       continue
        return
        end subroutine
!
!
        subroutine sphneu (cc, x, limn, maxn, maxlp, limbes, ndec, nex, sneuf, &
                           sneun, ineue, sneudf, sneudr)
!
!  purpose:     to calculate ratios of spherical Neumann functions
!               and ratios of their first derivatives for given c and x.
!               to calculate the Neumann function characteristics
!               and exponents. to calculate ratios of the first
!               derivatives of the corresponding Neumann functions.
!
!  parameters:
!
!     input:    cc     : complex c
!               x      : argument of spherical Neumann functions
!               limn   : the number of spherical Neumann function
!                        ratios calculated for given lnum,c,ndec,
!                        and maximum m desired
!               maxn   : dimension of sneuf and sneudf arrays
!               maxlp  : the number of values of scale factors
!                        that are calculated
!               limbes : dimension of spherical Bessel function ratios
!                        calculated for use in calculating Neumann
!                        functions
!               ndec   : precision for real(knd)
!               nex    : maximum exponent for real(knd)
!
!     output:   sneuf  : ratios of successive spherical Neumann
!                        functions of the same parity
!               sneun  : characteristic for the spherical
!                        Neumann functions
!               ineue  : exponent for the spherical
!                        Neumann functions
!               sneudf : ratios of first derivatives of successive
!                        spherical Neumann functions of the same parity
!               sneudr : ratios of first derivatives of spherical
!                        Neumann functions to the corresponding
!                        function
!
    integer :: iadj, ibes1, ibes2, ineue, iterm, itest, j, lim1, limb, limbes
    integer :: limn, maxlp, maxn, n, ndec, nex
!
!  real(knd) scalars
        SW_REAL adj, ci, cr, rn, rnn, test, x
!
!  complex scalars and arrays
        SW_COMPLEX cc, cx, cx2, sbes1, sbes2, stemp0, stemp1
        SW_COMPLEX sneudf(maxn), sneudr(maxlp), sneuf(maxn), &
                     sneun(maxn), sbesf(limbes)
!
!  integer arrays
        dimension ineue(maxn)
!
!  compute first kind ratios of Neumann functions and ratios
!  of their first derivatives
!
!        sneuf(k)=y(n=k,c*x)/y(n=k-2,c*x)
!        sneun(k)=(y(n=k-1),c*x)*10.e0_knd**(-ineue(k))
!        sneudf(k)=y'(n=k,c*x)/y'(n=k-2,c*x)
!        sneudr(k)=(y'(n=k-1),c*x)/y(n=k-1),c*x))
!
!  calculate j ratios below turning point by backward recursion
!
!       j(n,c*x)/j(n-1,c*x) = 1/( (2*n+1)/(c*x) - j(n+1,c*x)/j(n,c*x) )
!
        cx = cc * x
        cx2 = cx * cx
        cr = SW_CONVERT_REAL(cc)
        ci = aimag(cc)
        test = SW_LITERAL(1.0e0_knd,"1.0e0") / abs(cx)
        itest = -int(log10(abs(cx)))
        limb = 2 * int(abs(SW_CONVERT_REAL(cx)) + abs(aimag(cx)))
        lim1 = 2 * limb + 20
        if(limb < 2) limb = 2
        sbesf(lim1) = cx / (lim1 + lim1 + 1)
          do 10 n = lim1 - 1, 1,-1
          rn = SW_CONVERT_REAL(n + n + 1)
          sbesf(n) = SW_LITERAL(1.0e0_knd,"1.0e0") / (rn / cx - sbesf(n + 1))
10      continue
!
!  use relation with j's to compute y's from order zero
!  to the turning point. compute derivative ratios
!  at same time.
!
          if(SW_LITERAL(0.43e0_knd,"0.43e0") * x * ci <= nex / 3) go to 30
          adj = x * ci / log(SW_LITERAL(10.0e0_knd,"10.0e0"))
          iadj = int(adj)
          sbes1 = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd)* &
                  exp(SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),-SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * cr &
      & * x) / (SW_LITERAL(2.0e0_knd,"2.0e0") * cx)
          sbes1 = sbes1 * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (adj - iadj))
          iterm = int(log10(abs(sbes1)))
          ibes1 = iadj + iterm
          sbes1 = sbes1 * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (-iterm))
          sneun(1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * sbes1
          ineue(1) = ibes1
          sbes2 = sbes1 / cx + &
      & SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * sbes1
          sneuf(1) = sbes2 / sbes1
          iterm = int(log10(abs(sbes2)))
          ibes2 = ibes1 + iterm
          sbes2 = sbes2 * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (-iterm))
          sneun(2) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(1.0e0_knd,"1.0e0"),knd) * sbes2
          ineue(2) = ibes2
        sneudf(1) = -(cx - SW_LITERAL(2.0e0_knd,"2.0e0") * sneuf(1)) / (cx * sneuf(1))
        if(limb > limn) limb = limn
        j = 1
        sbes1 = sbes2
        ibes1 = ibes2
          do n = 2, limb
          j = j + 1
          rn = SW_CONVERT_REAL(n)
          rnn = SW_CONVERT_REAL(n - 1)
          sbes2 = sbesf(n) * sbes1
          iterm = int(log10(abs(sbes2)))
          sbes2 = sbes2 * (SW_LITERAL(10.0e0,"10.0e0") ** (-iterm))
          ibes2 = ibes1 + iterm
          sneun(n + 1) = sbesf(n) * sneun(n)
          if(ibes1 + ineue(n) < ndec + 10) &
          sneun(n + 1) = sneun(n + 1) - (SW_LITERAL(10.0e0_knd,"10.0e0") ** (-ibes1 - ineue(n)))/ &
                     (cx2 * sbes1)
          sneuf(n) = sneun(n + 1) / sneun(n)
          iterm = int(log10(abs(sneun(n + 1))))
          sneun(n + 1) = sneun(n + 1) * (SW_LITERAL(10.0e0_knd,"10.0e0") ** (-iterm))
          ineue(n + 1) = ineue(n) + iterm
          sneudf(n) = (cx - (rn + SW_LITERAL(1.0e0_knd,"1.0e0")) * sneuf(n)) / (rnn - cx * sneuf(n))
          if(ibes1 + ibes2 < itest) go to 20
          sbes1 = sbes2
          ibes1 = ibes2
          end do
20      limb = max(j, 2)
        go to 70
30      continue
        stemp0 = -cos(cx) / cx
        stemp1 = (stemp0 - sin(cx)) / cx
        sneuf(1) = stemp1 / stemp0
        sneun(1) = stemp0
        sneun(2) = stemp1
        sbes1 = sbesf(1) * sin(cx) / cx
        sneudf(1) = -(cx - SW_LITERAL(2.0e0_knd,"2.0e0") * sneuf(1)) / (cx * sneuf(1))
        if(limb > limn) limb = limn
        j = 1
          do 40 n = 2, limb
          j = j + 1
          rn = SW_CONVERT_REAL(n)
          rnn = SW_CONVERT_REAL(n - 1)
          sbes2 = sbesf(n) * sbes1
          sneun(n + 1) = sbesf(n) * sneun(n) - SW_LITERAL(1.0e0_knd,"1.0e0") / (cx2 * sbes1)
          sneuf(n) = sneun(n + 1) / sneun(n)
          sneudf(n) = (cx - (rn + SW_LITERAL(1.0e0_knd,"1.0e0")) * sneuf(n)) / (rnn - cx * sneuf(n))
          if(abs(sbes1 + sbes2) < test) go to 50
          sbes1 = sbes2
40        continue
50      limb = max(j, 2)
!
!  calculate characteristics and exponents for the Neumann functions
!  up to and including the turning point
        ineue(1) = int(log10(abs(stemp0)))
        sneun(1) = stemp0 * SW_LITERAL(10.0e0_knd,"10.0e0") ** (-ineue(1))
        ineue(2) = int(log10(abs(stemp1)))
        sneun(2) = stemp1 * SW_LITERAL(10.0e0_knd,"10.0e0") ** (-ineue(2))
          do 60 n = 3, limb
          ineue(n) = int(log10(abs(sneun(n))))
          sneun(n) = sneun(n) * SW_LITERAL(10.0e0_knd,"10.0e0") ** (-ineue(n))
60        continue
70      continue
!
!  use forward recursion from breakpoint to compute function ratios
!
!       y(n+1,c*x)/y(n,c*x)=(2*n+1)/(c*x)-1/(y(n,c*x)/y(n-1,c*x))
!
!  compute derivative ratios at same time using function ratios.
        if(limb == limn) go to 90
          do 80 n = limb + 1, limn
          rn = SW_CONVERT_REAL(n - 1, knd)
          rnn = SW_CONVERT_REAL(n + n - 1, knd)
          sneuf(n) = rnn / cx - SW_LITERAL(1.0e0_knd,"1.0e0") / sneuf(n - 1)
          sneudf(n) = (cx - (rn + SW_LITERAL(2.0e0_knd,"2.0e0")) * sneuf(n)) / (rn - cx * sneuf(n))
80        continue
90      continue
          sneuf(limn + 1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          sneuf(limn + 2) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          sneudf(limn + 1) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
          sneudf(limn + 2) = SW_CONVERT_COMPLEX(SW_LITERAL(0.0e0_knd,"0.0e0"),SW_LITERAL(0.0e0_knd,"0.0e0"),knd)
!
!  calculate the characteristics and exponents for Neumann
!  functions beyond the turning point by forward operation
!  on the Neumann function ratios:
        if(limb + 1 > maxlp) go to 110
          do 100 n = limb + 1, maxlp
          sneun(n) = sneun(n - 1) * sneuf(n - 1)
          ineue(n) = int(log10(abs(sneun(n))))
          sneun(n) = sneun(n) * SW_LITERAL(10.0e0_knd,"10.0e0") ** (-ineue(n))
          ineue(n) = ineue(n) + ineue(n - 1)
100       continue
110     continue
!
!  calculate the ratios of the first derivatives to the corresponding
!  spherical Neumann functions
          do 120 n = 1, maxlp
          rn = SW_CONVERT_REAL(n - 1)
          sneudr(n) = (rn / cx) - sneuf(n)
120       continue
!
!  calculate the ratios of successive functions and derivatives
!  of the same parity
          do 130 n = limn, 2,-1
          sneuf(n) = sneuf(n - 1) * sneuf(n)
          sneudf(n) = sneudf(n - 1) * sneudf(n)
130       continue
        return
        end subroutine
#ifdef SWF_PRECISION_MPFR
  ! Count lazy tables, temporary copies, caches and allocator overhead before main allocates.
  logical function mpfr_workspace_ok(jnebmax, jnenmax, lnum, maxd, maxdr, maxe, maxe2, maxint, maxj, maxlp, &
      & maxmp, maxn, maxp, maxpdr, maxq, maxt, narg, neta, ngau) result(allowed)
    integer, intent(in) :: jnebmax, jnenmax, lnum, maxd, maxdr, maxe, maxe2, maxint, maxj, maxlp, maxmp, maxn, &
      & maxp, maxpdr, maxq, maxt, narg, neta, ngau
    integer(c_int64_t) :: total, element_bytes, limit
    limit = mpfr_workspace_limit_bytes
    allowed = .false.
    mpfr_status = 4
    total = 1048576_c_int64_t
    if (total > limit) return
    if (max(0_c_int64_t,auxiliary_cache_limit_bytes) > limit-total) return
    total = total+max(0_c_int64_t,auxiliary_cache_limit_bytes)
    element_bytes = sw_real_bytes()
    if (.not.sw_account_workspace(total,element_bytes,24_c_int64_t,[int(lnum,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,8_c_int64_t,[int(lnum,c_int64_t),int(narg,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,4_c_int64_t,[int(lnum,c_int64_t) + 1_c_int64_t],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,36_c_int64_t,[int(maxd,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,4_c_int64_t,[int(maxdr,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,24_c_int64_t,[int(maxint,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,16_c_int64_t,[int(maxj,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,26_c_int64_t,[int(maxlp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,6_c_int64_t,[int(maxmp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,26_c_int64_t,[int(maxn,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,28_c_int64_t,[int(maxp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,8_c_int64_t,[int(maxt,c_int64_t),int(maxp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,4_c_int64_t,[int(maxpdr,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,8_c_int64_t,[int(maxq,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,32_c_int64_t,[int(maxt,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,4_c_int64_t,[int(ngau,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,4_c_int64_t,[int(maxe2,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,16_c_int64_t,[int(maxe,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,8_c_int64_t,[int(neta,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,8_c_int64_t,[int(jnebmax,c_int64_t),int(maxj,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,8_c_int64_t,[int(jnebmax,c_int64_t),int(maxlp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,6_c_int64_t,[int(jnebmax,c_int64_t),int(maxp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,4_c_int64_t,[int(jnenmax,c_int64_t),int(maxlp,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,12_c_int64_t,[int(jnenmax,c_int64_t),int(maxn,c_int64_t)],limit)) return
    if (.not.sw_account_workspace(total,element_bytes,6_c_int64_t,[int(jnenmax,c_int64_t),int(maxp,c_int64_t)],limit)) return
    mpfr_status = 0
    allowed = .true.
  end function mpfr_workspace_ok
  subroutine mpfr_clear_caches()
    integer :: slot
    do slot = 1, pleg_cache_slots
    call clear_pleg_cache_slot(slot)
    end do
    if(allocated(gauss_cache%x)) deallocate(gauss_cache%x)
    if(allocated(gauss_cache%w)) deallocate(gauss_cache%w)
    gauss_cache%bytes = 0_int64
    gauss_cache%valid = .false.
  end subroutine mpfr_clear_caches
#endif
end module
