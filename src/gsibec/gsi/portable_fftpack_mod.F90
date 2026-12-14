module portable_fftpack_mod
!$$$  module documentation block
!
! module:    portable_fftpack_mod
!
! abstract:  Compiler-portable, thread-safe, stack-resident Fortran 90 FFTPACK
!            real-to-complex and complex-to-real kernels compatible with
!            sp_vars%afft tables initialized by NCEPLIBS-ip (v5+) or
!            NCEPLIBS-sp (v2+). Eliminates 400+ KB per-call tmpafft copies and
!            185 KB spffte AUX2 heap allocations under -heap-arrays 32 while
!            preserving bit-for-bit identical results.
!
!$$$ end documentation block
  use m_kinds, only: i_kind, r_kind, r_double
  use constants, only: zero, one
  implicit none

  private
  public :: fftpack_extract_tables
  public :: portable_rfftb1
  public :: portable_rfftf1
  public :: portable_dcrft2
  public :: portable_drcft2

contains

  subroutine fftpack_extract_tables(n, afft, wa, ifac)
    integer(i_kind), intent(in ) :: n
    real(r_double),  intent(in ) :: afft(:)
    real(r_kind),    intent(out) :: wa(n)
    integer(i_kind), intent(out) :: ifac(15)

    integer(i_kind) :: i
    integer(4)      :: ifac_i4(16)
    integer(8)      :: ifac_i8(15)

    do i = 1, n
       wa(i) = real(afft(n + i), r_kind)
    end do

    ! Case 1: NCEPLIBS-ip 5.x (sp_mod F90: IFAC stored as REAL(8) values)
    if (afft(2*n + 1) == real(n, r_double)) then
       do i = 1, 15
          ifac(i) = nint(afft(2*n + i), i_kind)
       end do
    else
       ! Case 2: Classic NCEPLIBS-sp F77 (-i4 -r8): two INTEGER(4) per REAL(8)
       ifac_i4 = transfer(afft(2*n + 1 : 2*n + 8), ifac_i4, 16)
       if (ifac_i4(1) == int(n, 4)) then
          do i = 1, 15
             ifac(i) = int(ifac_i4(i), i_kind)
          end do
       else
          ! Case 3: Classic NCEPLIBS-sp F77 (-i8 -r8): one INTEGER(8) per REAL(8)
          ifac_i8 = transfer(afft(2*n + 1 : 2*n + 15), ifac_i8, 15)
          do i = 1, 15
             ifac(i) = int(ifac_i8(i), i_kind)
          end do
       end if
    end if
  end subroutine fftpack_extract_tables

  !-----------------------------------------------------------------------------
  ! Bit-identical replacement for: call spffte(imax, (imax+2)/2, imax, 2, f, g, +1, afft)
  !-----------------------------------------------------------------------------
  subroutine portable_dcrft2(imax, f, g, ch, wa, ifac)
    integer(i_kind), intent(in   ) :: imax
    real(r_kind),    intent(in   ) :: f(imax+2, 2)
    real(r_kind),    intent(  out) :: g(imax, 2)
    real(r_kind),    intent(inout) :: ch(imax)
    real(r_kind),    intent(in   ) :: wa(imax)
    integer(i_kind), intent(in   ) :: ifac(15)

    integer(i_kind) :: i

    g(1,1) = f(1,1)
    g(1,2) = f(1,2)
    do i = 2, imax
       g(i,1) = f(i+1,1)
       g(i,2) = f(i+1,2)
    end do
    if (imax > 1) then
       call portable_rfftb1(imax, g(:,1), ch, wa, ifac)
       call portable_rfftb1(imax, g(:,2), ch, wa, ifac)
    end if
  end subroutine portable_dcrft2

  !-----------------------------------------------------------------------------
  ! Bit-identical replacement for: call spffte(imax, (imax+2)/2, imax, 2, f, g, -1, afft)
  !-----------------------------------------------------------------------------
  subroutine portable_drcft2(imax, f, g, ch, wa, ifac)
    integer(i_kind), intent(in   ) :: imax
    real(r_kind),    intent(  out) :: f(imax+2, 2)
    real(r_kind),    intent(in   ) :: g(imax, 2)
    real(r_kind),    intent(inout) :: ch(imax)
    real(r_kind),    intent(in   ) :: wa(imax)
    integer(i_kind), intent(in   ) :: ifac(15)

    integer(i_kind) :: i
    real(r_kind)    :: scale_inv

    scale_inv = one / real(imax, r_kind)
    do i = 1, imax
       f(i,1) = g(i,1)
       f(i,2) = g(i,2)
    end do
    if (imax > 1) then
       call portable_rfftf1(imax, f(1:imax,1), ch, wa, ifac)
       call portable_rfftf1(imax, f(1:imax,2), ch, wa, ifac)
    end if
    do i = 1, imax
       f(i,1) = scale_inv * f(i,1)
       f(i,2) = scale_inv * f(i,2)
    end do
    do i = imax, 2, -1
       f(i+1,1) = f(i,1)
       f(i+1,2) = f(i,2)
    end do
    f(2,1)      = zero
    f(2,2)      = zero
    f(imax+2,1) = zero
    f(imax+2,2) = zero
  end subroutine portable_drcft2

  subroutine portable_rfftb1(n, c, ch, wa, ifac)
    integer(i_kind), intent(in   ) :: n
    real(r_kind),    intent(inout) :: c(n), ch(n)
    real(r_kind),    intent(in   ) :: wa(n)
    integer(i_kind), intent(in   ) :: ifac(15)

    integer(i_kind) :: nf, na, l1, iw, k1, ip, l2, ido, idl1, ix2, ix3, ix4, i

    nf = ifac(2)
    na = 0
    l1 = 1
    iw = 1
    do k1 = 1, nf
       ip   = ifac(k1 + 2)
       l2   = ip * l1
       ido  = n / l2
       idl1 = ido * l1
       if (ip == 4) then
          ix2 = iw  + ido
          ix3 = ix2 + ido
          if (na == 0) then
             call radb4(ido, l1, c, ch, wa(iw), wa(ix2), wa(ix3))
          else
             call radb4(ido, l1, ch, c, wa(iw), wa(ix2), wa(ix3))
          end if
          na = 1 - na
       else if (ip == 2) then
          if (na == 0) then
             call radb2(ido, l1, c, ch, wa(iw))
          else
             call radb2(ido, l1, ch, c, wa(iw))
          end if
          na = 1 - na
       else if (ip == 3) then
          ix2 = iw + ido
          if (na == 0) then
             call radb3(ido, l1, c, ch, wa(iw), wa(ix2))
          else
             call radb3(ido, l1, ch, c, wa(iw), wa(ix2))
          end if
          na = 1 - na
       else if (ip == 5) then
          ix2 = iw  + ido
          ix3 = ix2 + ido
          ix4 = ix3 + ido
          if (na == 0) then
             call radb5(ido, l1, c, ch, wa(iw), wa(ix2), wa(ix3), wa(ix4))
          else
             call radb5(ido, l1, ch, c, wa(iw), wa(ix2), wa(ix3), wa(ix4))
          end if
          na = 1 - na
       else
          if (na == 0) then
             call radbg(ido, ip, l1, idl1, c, c, c, ch, ch, wa(iw))
          else
             call radbg(ido, ip, l1, idl1, ch, ch, ch, c, c, wa(iw))
          end if
          if (ido == 1) na = 1 - na
       end if
       l1 = l2
       iw = iw + (ip - 1) * ido
    end do
    if (na == 0) return
    do i = 1, n
       c(i) = ch(i)
    end do
  end subroutine portable_rfftb1

  subroutine portable_rfftf1(n, c, ch, wa, ifac)
    integer(i_kind), intent(in   ) :: n
    real(r_kind),    intent(inout) :: c(n), ch(n)
    real(r_kind),    intent(in   ) :: wa(n)
    integer(i_kind), intent(in   ) :: ifac(15)

    integer(i_kind) :: nf, na, l2, iw, k1, kh, ip, l1, ido, idl1, ix2, ix3, ix4, i

    nf = ifac(2)
    na = 1
    l2 = n
    iw = n
    do k1 = 1, nf
       kh   = nf - k1
       ip   = ifac(kh + 3)
       l1   = l2 / ip
       ido  = n / l2
       idl1 = ido * l1
       iw   = iw - (ip - 1) * ido
       na   = 1 - na
       if (ip == 4) then
          ix2 = iw  + ido
          ix3 = ix2 + ido
          if (na == 0) then
             call radf4(ido, l1, c, ch, wa(iw), wa(ix2), wa(ix3))
          else
             call radf4(ido, l1, ch, c, wa(iw), wa(ix2), wa(ix3))
          end if
       else if (ip == 2) then
          if (na == 0) then
             call radf2(ido, l1, c, ch, wa(iw))
          else
             call radf2(ido, l1, ch, c, wa(iw))
          end if
       else if (ip == 3) then
          ix2 = iw + ido
          if (na == 0) then
             call radf3(ido, l1, c, ch, wa(iw), wa(ix2))
          else
             call radf3(ido, l1, ch, c, wa(iw), wa(ix2))
          end if
       else if (ip == 5) then
          ix2 = iw  + ido
          ix3 = ix2 + ido
          ix4 = ix3 + ido
          if (na == 0) then
             call radf5(ido, l1, c, ch, wa(iw), wa(ix2), wa(ix3), wa(ix4))
          else
             call radf5(ido, l1, ch, c, wa(iw), wa(ix2), wa(ix3), wa(ix4))
          end if
       else
          if (ido == 1) na = 1 - na
          if (na == 0) then
             call radfg(ido, ip, l1, idl1, c, c, c, ch, ch, wa(iw))
             na = 1
          else
             call radfg(ido, ip, l1, idl1, ch, ch, ch, c, c, wa(iw))
             na = 0
          end if
       end if
       l2 = l1
    end do
    if (na == 1) return
    do i = 1, n
       c(i) = ch(i)
    end do
  end subroutine portable_rfftf1

  subroutine radb2(ido, l1, cc, ch, wa1)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,2,l1), wa1(*)
    real(r_kind),    intent(inout) :: ch(ido,l1,2)
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind)    :: tr2, ti2

    do k = 1, l1
       ch(1,k,1) = cc(1,1,k) + cc(ido,2,k)
       ch(1,k,2) = cc(1,1,k) - cc(ido,2,k)
    end do
    if (ido < 2) return
    if (ido > 2) then
       idp2 = ido + 2
       do k = 1, l1
          do i = 3, ido, 2
             ic = idp2 - i
             ch(i-1,k,1) = cc(i-1,1,k) + cc(ic-1,2,k)
             tr2         = cc(i-1,1,k) - cc(ic-1,2,k)
             ch(i,k,1)   = cc(i,1,k)   - cc(ic,2,k)
             ti2         = cc(i,1,k)   + cc(ic,2,k)
             ch(i-1,k,2) = wa1(i-2)*tr2 - wa1(i-1)*ti2
             ch(i,k,2)   = wa1(i-2)*ti2 + wa1(i-1)*tr2
          end do
       end do
       if (mod(ido,2) == 1) return
    end if
    do k = 1, l1
       ch(ido,k,1) =   cc(ido,1,k) + cc(ido,1,k)
       ch(ido,k,2) = -(cc(1,2,k)   + cc(1,2,k))
    end do
  end subroutine radb2

  subroutine radb3(ido, l1, cc, ch, wa1, wa2)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,3,l1), wa1(*), wa2(*)
    real(r_kind),    intent(inout) :: ch(ido,l1,3)
    real(r_kind), parameter :: taur = -0.5_r_kind, taui = 0.866025403784439_r_kind
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind) :: tr2, cr2, ci3, ti2, ci2, cr3, dr2, dr3, di2, di3

    do k = 1, l1
       tr2       = cc(ido,2,k) + cc(ido,2,k)
       cr2       = cc(1,1,k) + taur*tr2
       ch(1,k,1) = cc(1,1,k) + tr2
       ci3       = taui*(cc(1,3,k) + cc(1,3,k))
       ch(1,k,2) = cr2 - ci3
       ch(1,k,3) = cr2 + ci3
    end do
    if (ido == 1) return
    idp2 = ido + 2
    do k = 1, l1
       do i = 3, ido, 2
          ic = idp2 - i
          tr2         = cc(i-1,3,k) + cc(ic-1,2,k)
          cr2         = cc(i-1,1,k) + taur*tr2
          ch(i-1,k,1) = cc(i-1,1,k) + tr2
          ti2         = cc(i,3,k)   - cc(ic,2,k)
          ci2         = cc(i,1,k)   + taur*ti2
          ch(i,k,1)   = cc(i,1,k)   + ti2
          cr3         = taui*(cc(i-1,3,k) - cc(ic-1,2,k))
          ci3         = taui*(cc(i,3,k)   + cc(ic,2,k))
          dr2         = cr2 - ci3
          dr3         = cr2 + ci3
          di2         = ci2 + cr3
          di3         = ci2 - cr3
          ch(i-1,k,2) = wa1(i-2)*dr2 - wa1(i-1)*di2
          ch(i,k,2)   = wa1(i-2)*di2 + wa1(i-1)*dr2
          ch(i-1,k,3) = wa2(i-2)*dr3 - wa2(i-1)*di3
          ch(i,k,3)   = wa2(i-2)*di3 + wa2(i-1)*dr3
       end do
    end do
  end subroutine radb3

  subroutine radb4(ido, l1, cc, ch, wa1, wa2, wa3)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,4,l1), wa1(*), wa2(*), wa3(*)
    real(r_kind),    intent(inout) :: ch(ido,l1,4)
    real(r_kind), parameter :: sqrt2 = 1.414213562373095_r_kind
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind) :: tr1, tr2, tr3, tr4, ti1, ti2, ti3, ti4, cr2, cr3, cr4, ci2, ci3, ci4

    do k = 1, l1
       tr1       = cc(1,1,k)   - cc(ido,4,k)
       tr2       = cc(1,1,k)   + cc(ido,4,k)
       tr3       = cc(ido,2,k) + cc(ido,2,k)
       tr4       = cc(1,3,k)   + cc(1,3,k)
       ch(1,k,1) = tr2 + tr3
       ch(1,k,2) = tr1 - tr4
       ch(1,k,3) = tr2 - tr3
       ch(1,k,4) = tr1 + tr4
    end do
    if (ido < 2) return
    if (ido > 2) then
       idp2 = ido + 2
       do k = 1, l1
          do i = 3, ido, 2
             ic = idp2 - i
             ti1         = cc(i,1,k)   + cc(ic,4,k)
             ti2         = cc(i,1,k)   - cc(ic,4,k)
             ti3         = cc(i,3,k)   - cc(ic,2,k)
             tr4         = cc(i,3,k)   + cc(ic,2,k)
             tr1         = cc(i-1,1,k) - cc(ic-1,4,k)
             tr2         = cc(i-1,1,k) + cc(ic-1,4,k)
             ti4         = cc(i-1,3,k) - cc(ic-1,2,k)
             tr3         = cc(i-1,3,k) + cc(ic-1,2,k)
             ch(i-1,k,1) = tr2 + tr3
             cr3         = tr2 - tr3
             ch(i,k,1)   = ti2 + ti3
             ci3         = ti2 - ti3
             cr2         = tr1 - tr4
             cr4         = tr1 + tr4
             ci2         = ti1 + ti4
             ci4         = ti1 - ti4
             ch(i-1,k,2) = wa1(i-2)*cr2 - wa1(i-1)*ci2
             ch(i,k,2)   = wa1(i-2)*ci2 + wa1(i-1)*cr2
             ch(i-1,k,3) = wa2(i-2)*cr3 - wa2(i-1)*ci3
             ch(i,k,3)   = wa2(i-2)*ci3 + wa2(i-1)*cr3
             ch(i-1,k,4) = wa3(i-2)*cr4 - wa3(i-1)*ci4
             ch(i,k,4)   = wa3(i-2)*ci4 + wa3(i-1)*cr4
          end do
       end do
       if (mod(ido,2) == 1) return
    end if
    do k = 1, l1
       ti1         = cc(1,2,k)   + cc(1,4,k)
       ti2         = cc(1,4,k)   - cc(1,2,k)
       tr1         = cc(ido,1,k) - cc(ido,3,k)
       tr2         = cc(ido,1,k) + cc(ido,3,k)
       ch(ido,k,1) = tr2 + tr2
       ch(ido,k,2) = sqrt2*(tr1 - ti1)
       ch(ido,k,3) = ti2 + ti2
       ch(ido,k,4) = -sqrt2*(tr1 + ti1)
    end do
  end subroutine radb4

  subroutine radb5(ido, l1, cc, ch, wa1, wa2, wa3, wa4)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,5,l1), wa1(*), wa2(*), wa3(*), wa4(*)
    real(r_kind),    intent(inout) :: ch(ido,l1,5)
    real(r_kind), parameter :: tr11 =  0.309016994374947_r_kind, ti11 = 0.951056516295154_r_kind
    real(r_kind), parameter :: tr12 = -0.809016994374947_r_kind, ti12 = 0.587785252292473_r_kind
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind) :: ti5, ti4, tr2, tr3, cr2, cr3, ci5, ci4, ti2, ti3, tr5, tr4
    real(r_kind) :: ci2, ci3, cr5, cr4, dr3, dr4, di3, di4, dr5, dr2, di5, di2

    do k = 1, l1
       ti5       = cc(1,3,k)   + cc(1,3,k)
       ti4       = cc(1,5,k)   + cc(1,5,k)
       tr2       = cc(ido,2,k) + cc(ido,2,k)
       tr3       = cc(ido,4,k) + cc(ido,4,k)
       ch(1,k,1) = cc(1,1,k)   + tr2 + tr3
       cr2       = cc(1,1,k)   + tr11*tr2 + tr12*tr3
       cr3       = cc(1,1,k)   + tr12*tr2 + tr11*tr3
       ci5       = ti11*ti5    + ti12*ti4
       ci4       = ti12*ti5    - ti11*ti4
       ch(1,k,2) = cr2 - ci5
       ch(1,k,3) = cr3 - ci4
       ch(1,k,4) = cr3 + ci4
       ch(1,k,5) = cr2 + ci5
    end do
    if (ido == 1) return
    idp2 = ido + 2
    do k = 1, l1
       do i = 3, ido, 2
          ic = idp2 - i
          ti5         = cc(i,3,k)   + cc(ic,2,k)
          ti2         = cc(i,3,k)   - cc(ic,2,k)
          ti4         = cc(i,5,k)   + cc(ic,4,k)
          ti3         = cc(i,5,k)   - cc(ic,4,k)
          tr5         = cc(i-1,3,k) - cc(ic-1,2,k)
          tr2         = cc(i-1,3,k) + cc(ic-1,2,k)
          tr4         = cc(i-1,5,k) - cc(ic-1,4,k)
          tr3         = cc(i-1,5,k) + cc(ic-1,4,k)
          ch(i-1,k,1) = cc(i-1,1,k) + tr2 + tr3
          ch(i,k,1)   = cc(i,1,k)   + ti2 + ti3
          cr2         = cc(i-1,1,k) + tr11*tr2 + tr12*tr3
          ci2         = cc(i,1,k)   + tr11*ti2 + tr12*ti3
          cr3         = cc(i-1,1,k) + tr12*tr2 + tr11*tr3
          ci3         = cc(i,1,k)   + tr12*ti2 + tr11*ti3
          cr5         = ti11*tr5    + ti12*tr4
          ci5         = ti11*ti5    + ti12*ti4
          cr4         = ti12*tr5    - ti11*tr4
          ci4         = ti12*ti5    - ti11*ti4
          dr3         = cr3 - ci4
          dr4         = cr3 + ci4
          di3         = ci3 + cr4
          di4         = ci3 - cr4
          dr5         = cr2 + ci5
          dr2         = cr2 - ci5
          di5         = ci2 - cr5
          di2         = ci2 + cr5
          ch(i-1,k,2) = wa1(i-2)*dr2 - wa1(i-1)*di2
          ch(i,k,2)   = wa1(i-2)*di2 + wa1(i-1)*dr2
          ch(i-1,k,3) = wa2(i-2)*dr3 - wa2(i-1)*di3
          ch(i,k,3)   = wa2(i-2)*di3 + wa2(i-1)*dr3
          ch(i-1,k,4) = wa3(i-2)*dr4 - wa3(i-1)*di4
          ch(i,k,4)   = wa3(i-2)*di4 + wa3(i-1)*dr4
          ch(i-1,k,5) = wa4(i-2)*dr5 - wa4(i-1)*di5
          ch(i,k,5)   = wa4(i-2)*di5 + wa4(i-1)*dr5
       end do
    end do
  end subroutine radb5

  subroutine radbg(ido, ip, l1, idl1, cc, c1, c2, ch, ch2, wa)
    integer(i_kind), intent(in   ) :: ido, ip, l1, idl1
    real(r_kind),    intent(in   ) :: cc(ido,ip,l1), wa(*)
    real(r_kind),    intent(inout) :: c1(ido,l1,ip), c2(idl1,ip), ch(ido,l1,ip), ch2(idl1,ip)
    real(r_kind), parameter :: tpi = 6.28318530717959_r_kind
    integer(i_kind) :: idp2, nbd, ipp2, ipph, k, i, j, jc, j2, ic, l, lc, ik, is, idij
    real(r_kind) :: arg, dcp, dsp, ar1, ai1, ar1h, dc2, ds2, ar2, ai2, ar2h

    arg  = tpi / real(ip, r_kind)
    dcp  = cos(arg)
    dsp  = sin(arg)
    idp2 = ido + 2
    nbd  = (ido - 1) / 2
    ipp2 = ip + 2
    ipph = (ip + 1) / 2
    if (ido >= l1) then
       do k = 1, l1
          do i = 1, ido
             ch(i,k,1) = cc(i,1,k)
          end do
       end do
    else
       do i = 1, ido
          do k = 1, l1
             ch(i,k,1) = cc(i,1,k)
          end do
       end do
    end if
    do j = 2, ipph
       jc = ipp2 - j
       j2 = j + j
       do k = 1, l1
          ch(1,k,j)  = cc(ido,j2-2,k) + cc(ido,j2-2,k)
          ch(1,k,jc) = cc(1,j2-1,k)   + cc(1,j2-1,k)
       end do
    end do
    if (ido /= 1) then
       if (nbd >= l1) then
          do j = 2, ipph
             jc = ipp2 - j
             do k = 1, l1
                do i = 3, ido, 2
                   ic = idp2 - i
                   ch(i-1,k,j)  = cc(i-1,2*j-1,k) + cc(ic-1,2*j-2,k)
                   ch(i-1,k,jc) = cc(i-1,2*j-1,k) - cc(ic-1,2*j-2,k)
                   ch(i,k,j)    = cc(i,2*j-1,k)   - cc(ic,2*j-2,k)
                   ch(i,k,jc)   = cc(i,2*j-1,k)   + cc(ic,2*j-2,k)
                end do
             end do
          end do
       else
          do j = 2, ipph
             jc = ipp2 - j
             do i = 3, ido, 2
                ic = idp2 - i
                do k = 1, l1
                   ch(i-1,k,j)  = cc(i-1,2*j-1,k) + cc(ic-1,2*j-2,k)
                   ch(i-1,k,jc) = cc(i-1,2*j-1,k) - cc(ic-1,2*j-2,k)
                   ch(i,k,j)    = cc(i,2*j-1,k)   - cc(ic,2*j-2,k)
                   ch(i,k,jc)   = cc(i,2*j-1,k)   + cc(ic,2*j-2,k)
                end do
             end do
          end do
       end if
    end if
    ar1 = 1.0_r_kind
    ai1 = 0.0_r_kind
    do l = 2, ipph
       lc   = ipp2 - l
       ar1h = dcp*ar1 - dsp*ai1
       ai1  = dcp*ai1 + dsp*ar1
       ar1  = ar1h
       do ik = 1, idl1
          c2(ik,l)  = ch2(ik,1) + ar1*ch2(ik,2)
          c2(ik,lc) = ai1*ch2(ik,ip)
       end do
       dc2 = ar1; ds2 = ai1; ar2 = ar1; ai2 = ai1
       do j = 3, ipph
          jc   = ipp2 - j
          ar2h = dc2*ar2 - ds2*ai2
          ai2  = dc2*ai2 + ds2*ar2
          ar2  = ar2h
          do ik = 1, idl1
             c2(ik,l)  = c2(ik,l)  + ar2*ch2(ik,j)
             c2(ik,lc) = c2(ik,lc) + ai2*ch2(ik,jc)
          end do
       end do
    end do
    do j = 2, ipph
       do ik = 1, idl1
          ch2(ik,1) = ch2(ik,1) + ch2(ik,j)
       end do
    end do
    do j = 2, ipph
       jc = ipp2 - j
       do k = 1, l1
          ch(1,k,j)  = c1(1,k,j) - c1(1,k,jc)
          ch(1,k,jc) = c1(1,k,j) + c1(1,k,jc)
       end do
    end do
    if (ido /= 1) then
       if (nbd >= l1) then
          do j = 2, ipph
             jc = ipp2 - j
             do k = 1, l1
                do i = 3, ido, 2
                   ch(i-1,k,j)  = c1(i-1,k,j) - c1(i,k,jc)
                   ch(i-1,k,jc) = c1(i-1,k,j) + c1(i,k,jc)
                   ch(i,k,j)    = c1(i,k,j)   + c1(i-1,k,jc)
                   ch(i,k,jc)   = c1(i,k,j)   - c1(i-1,k,jc)
                end do
             end do
          end do
       else
          do j = 2, ipph
             jc = ipp2 - j
             do i = 3, ido, 2
                do k = 1, l1
                   ch(i-1,k,j)  = c1(i-1,k,j) - c1(i,k,jc)
                   ch(i-1,k,jc) = c1(i-1,k,j) + c1(i,k,jc)
                   ch(i,k,j)    = c1(i,k,j)   + c1(i-1,k,jc)
                   ch(i,k,jc)   = c1(i,k,j)   - c1(i-1,k,jc)
                end do
             end do
          end do
       end if
    end if
    if (ido == 1) return
    do ik = 1, idl1
       c2(ik,1) = ch2(ik,1)
    end do
    do j = 2, ip
       do k = 1, l1
          c1(1,k,j) = ch(1,k,j)
       end do
    end do
    if (nbd <= l1) then
       is = -ido
       do j = 2, ip
          is   = is + ido
          idij = is
          do i = 3, ido, 2
             idij = idij + 2
             do k = 1, l1
                c1(i-1,k,j) = wa(idij-1)*ch(i-1,k,j) - wa(idij)*ch(i,k,j)
                c1(i,k,j)   = wa(idij-1)*ch(i,k,j)   + wa(idij)*ch(i-1,k,j)
             end do
          end do
       end do
    else
       is = -ido
       do j = 2, ip
          is = is + ido
          do k = 1, l1
             idij = is
             do i = 3, ido, 2
                idij = idij + 2
                c1(i-1,k,j) = wa(idij-1)*ch(i-1,k,j) - wa(idij)*ch(i,k,j)
                c1(i,k,j)   = wa(idij-1)*ch(i,k,j)   + wa(idij)*ch(i-1,k,j)
             end do
          end do
       end do
    end if
  end subroutine radbg

  subroutine radf2(ido, l1, cc, ch, wa1)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,l1,2), wa1(*)
    real(r_kind),    intent(inout) :: ch(ido,2,l1)
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind)    :: tr2, ti2

    do k = 1, l1
       ch(1,1,k)   = cc(1,k,1) + cc(1,k,2)
       ch(ido,2,k) = cc(1,k,1) - cc(1,k,2)
    end do
    if (ido < 2) return
    if (ido > 2) then
       idp2 = ido + 2
       do k = 1, l1
          do i = 3, ido, 2
             ic = idp2 - i
             tr2          = wa1(i-2)*cc(i-1,k,2) + wa1(i-1)*cc(i,k,2)
             ti2          = wa1(i-2)*cc(i,k,2)   - wa1(i-1)*cc(i-1,k,2)
             ch(i,1,k)    = cc(i,k,1)   + ti2
             ch(ic,2,k)   = ti2         - cc(i,k,1)
             ch(i-1,1,k)  = cc(i-1,k,1) + tr2
             ch(ic-1,2,k) = cc(i-1,k,1) - tr2
          end do
       end do
       if (mod(ido,2) == 1) return
    end if
    do k = 1, l1
       ch(1,2,k)   = -cc(ido,k,2)
       ch(ido,1,k) =  cc(ido,k,1)
    end do
  end subroutine radf2

  subroutine radf3(ido, l1, cc, ch, wa1, wa2)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,l1,3), wa1(*), wa2(*)
    real(r_kind),    intent(inout) :: ch(ido,3,l1)
    real(r_kind), parameter :: taur = -0.5_r_kind, taui = 0.866025403784439_r_kind
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind) :: cr2, dr2, di2, dr3, di3, ci2, tr2, ti2, tr3, ti3

    do k = 1, l1
       cr2         = cc(1,k,2) + cc(1,k,3)
       ch(1,1,k)   = cc(1,k,1) + cr2
       ch(1,3,k)   = taui*(cc(1,k,3) - cc(1,k,2))
       ch(ido,2,k) = cc(1,k,1) + taur*cr2
    end do
    if (ido == 1) return
    idp2 = ido + 2
    do k = 1, l1
       do i = 3, ido, 2
          ic = idp2 - i
          dr2          = wa1(i-2)*cc(i-1,k,2) + wa1(i-1)*cc(i,k,2)
          di2          = wa1(i-2)*cc(i,k,2)   - wa1(i-1)*cc(i-1,k,2)
          dr3          = wa2(i-2)*cc(i-1,k,3) + wa2(i-1)*cc(i,k,3)
          di3          = wa2(i-2)*cc(i,k,3)   - wa2(i-1)*cc(i-1,k,3)
          cr2          = dr2 + dr3
          ci2          = di2 + di3
          ch(i-1,1,k)  = cc(i-1,k,1) + cr2
          ch(i,1,k)    = cc(i,k,1)   + ci2
          tr2          = cc(i-1,k,1) + taur*cr2
          ti2          = cc(i,k,1)   + taur*ci2
          tr3          = taui*(di2 - di3)
          ti3          = taui*(dr3 - dr2)
          ch(i-1,3,k)  = tr2 + tr3
          ch(ic-1,2,k) = tr2 - tr3
          ch(i,3,k)    = ti2 + ti3
          ch(ic,2,k)   = ti3 - ti2
       end do
    end do
  end subroutine radf3

  subroutine radf4(ido, l1, cc, ch, wa1, wa2, wa3)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,l1,4), wa1(*), wa2(*), wa3(*)
    real(r_kind),    intent(inout) :: ch(ido,4,l1)
    real(r_kind), parameter :: hsqt2 = 0.7071067811865475_r_kind
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind) :: tr1, tr2, cr2, ci2, cr3, ci3, cr4, ci4, tr4, ti1, ti4, ti2, ti3, tr3

    do k = 1, l1
       tr1         = cc(1,k,2) + cc(1,k,4)
       tr2         = cc(1,k,1) + cc(1,k,3)
       ch(1,1,k)   = tr1 + tr2
       ch(ido,4,k) = tr2 - tr1
       ch(ido,2,k) = cc(1,k,1) - cc(1,k,3)
       ch(1,3,k)   = cc(1,k,4) - cc(1,k,2)
    end do
    if (ido < 2) return
    if (ido > 2) then
       idp2 = ido + 2
       do k = 1, l1
          do i = 3, ido, 2
             ic = idp2 - i
             cr2          = wa1(i-2)*cc(i-1,k,2) + wa1(i-1)*cc(i,k,2)
             ci2          = wa1(i-2)*cc(i,k,2)   - wa1(i-1)*cc(i-1,k,2)
             cr3          = wa2(i-2)*cc(i-1,k,3) + wa2(i-1)*cc(i,k,3)
             ci3          = wa2(i-2)*cc(i,k,3)   - wa2(i-1)*cc(i-1,k,3)
             cr4          = wa3(i-2)*cc(i-1,k,4) + wa3(i-1)*cc(i,k,4)
             ci4          = wa3(i-2)*cc(i,k,4)   - wa3(i-1)*cc(i-1,k,4)
             tr1          = cr2 + cr4
             tr4          = cr4 - cr2
             ti1          = ci2 + ci4
             ti4          = ci2 - ci4
             ti2          = cc(i,k,1)   + ci3
             ti3          = cc(i,k,1)   - ci3
             tr2          = cc(i-1,k,1) + cr3
             tr3          = cc(i-1,k,1) - cr3
             ch(i-1,1,k)  = tr1 + tr2
             ch(ic-1,4,k) = tr2 - tr1
             ch(i,1,k)    = ti1 + ti2
             ch(ic,4,k)   = ti1 - ti2
             ch(i-1,3,k)  = ti4 + tr3
             ch(ic-1,2,k) = tr3 - ti4
             ch(i,3,k)    = tr4 + ti3
             ch(ic,2,k)   = tr4 - ti3
          end do
       end do
       if (mod(ido,2) == 1) return
    end if
    do k = 1, l1
       ti1         = -hsqt2*(cc(ido,k,2) + cc(ido,k,4))
       tr1         =  hsqt2*(cc(ido,k,2) - cc(ido,k,4))
       ch(ido,1,k) = tr1 + cc(ido,k,1)
       ch(ido,3,k) = cc(ido,k,1) - tr1
       ch(1,2,k)   = ti1 - cc(ido,k,3)
       ch(1,4,k)   = ti1 + cc(ido,k,3)
    end do
  end subroutine radf4

  subroutine radf5(ido, l1, cc, ch, wa1, wa2, wa3, wa4)
    integer(i_kind), intent(in   ) :: ido, l1
    real(r_kind),    intent(in   ) :: cc(ido,l1,5), wa1(*), wa2(*), wa3(*), wa4(*)
    real(r_kind),    intent(inout) :: ch(ido,5,l1)
    real(r_kind), parameter :: tr11 =  0.309016994374947_r_kind, ti11 = 0.951056516295154_r_kind
    real(r_kind), parameter :: tr12 = -0.809016994374947_r_kind, ti12 = 0.587785252292473_r_kind
    integer(i_kind) :: k, i, ic, idp2
    real(r_kind) :: cr2, ci5, cr3, ci4, dr2, di2, dr3, di3, dr4, di4, dr5, di5
    real(r_kind) :: cr5, ci2, cr4, ci3, tr2, ti2, tr3, ti3, tr5, ti5, tr4, ti4

    do k = 1, l1
       cr2         = cc(1,k,5) + cc(1,k,2)
       ci5         = cc(1,k,5) - cc(1,k,2)
       cr3         = cc(1,k,4) + cc(1,k,3)
       ci4         = cc(1,k,4) - cc(1,k,3)
       ch(1,1,k)   = cc(1,k,1) + cr2 + cr3
       ch(ido,2,k) = cc(1,k,1) + tr11*cr2 + tr12*cr3
       ch(1,3,k)   = ti11*ci5  + ti12*ci4
       ch(ido,4,k) = cc(1,k,1) + tr12*cr2 + tr11*cr3
       ch(1,5,k)   = ti12*ci5  - ti11*ci4
    end do
    if (ido == 1) return
    idp2 = ido + 2
    do k = 1, l1
       do i = 3, ido, 2
          ic = idp2 - i
          dr2          = wa1(i-2)*cc(i-1,k,2) + wa1(i-1)*cc(i,k,2)
          di2          = wa1(i-2)*cc(i,k,2)   - wa1(i-1)*cc(i-1,k,2)
          dr3          = wa2(i-2)*cc(i-1,k,3) + wa2(i-1)*cc(i,k,3)
          di3          = wa2(i-2)*cc(i,k,3)   - wa2(i-1)*cc(i-1,k,3)
          dr4          = wa3(i-2)*cc(i-1,k,4) + wa3(i-1)*cc(i,k,4)
          di4          = wa3(i-2)*cc(i,k,4)   - wa3(i-1)*cc(i-1,k,4)
          dr5          = wa4(i-2)*cc(i-1,k,5) + wa4(i-1)*cc(i,k,5)
          di5          = wa4(i-2)*cc(i,k,5)   - wa4(i-1)*cc(i-1,k,5)
          cr2          = dr2 + dr5
          ci5          = dr5 - dr2
          cr5          = di2 - di5
          ci2          = di2 + di5
          cr3          = dr3 + dr4
          ci4          = dr4 - dr3
          cr4          = di3 - di4
          ci3          = di3 + di4
          ch(i-1,1,k)  = cc(i-1,k,1) + cr2 + cr3
          ch(i,1,k)    = cc(i,k,1)   + ci2 + ci3
          tr2          = cc(i-1,k,1) + tr11*cr2 + tr12*cr3
          ti2          = cc(i,k,1)   + tr11*ci2 + tr12*ci3
          tr3          = cc(i-1,k,1) + tr12*cr2 + tr11*cr3
          ti3          = cc(i,k,1)   + tr12*ci2 + tr11*ci3
          tr5          = ti11*cr5    + ti12*cr4
          ti5          = ti11*ci5    + ti12*ci4
          tr4          = ti12*cr5    - ti11*cr4
          ti4          = ti12*ci5    - ti11*ci4
          ch(i-1,3,k)  = tr2 + tr5
          ch(ic-1,2,k) = tr2 - tr5
          ch(i,3,k)    = ti2 + ti5
          ch(ic,2,k)   = ti5 - ti2
          ch(i-1,5,k)  = tr3 + tr4
          ch(ic-1,4,k) = tr3 - tr4
          ch(i,5,k)    = ti3 + ti4
          ch(ic,4,k)   = ti4 - ti3
       end do
    end do
  end subroutine radf5

  subroutine radfg(ido, ip, l1, idl1, cc, c1, c2, ch, ch2, wa)
    integer(i_kind), intent(in   ) :: ido, ip, l1, idl1
    real(r_kind),    intent(in   ) :: wa(*)
    real(r_kind),    intent(inout) :: cc(ido,ip,l1), c1(ido,l1,ip), c2(idl1,ip), &
                                      ch(ido,l1,ip), ch2(idl1,ip)
    real(r_kind), parameter :: tpi = 6.28318530717959_r_kind
    integer(i_kind) :: ipph, ipp2, idp2, nbd, ik, j, k, is, idij, i, jc, l, lc, j2, ic
    real(r_kind) :: arg, dcp, dsp, ar1, ai1, ar1h, dc2, ds2, ar2, ai2, ar2h

    arg  = tpi / real(ip, r_kind)
    dcp  = cos(arg)
    dsp  = sin(arg)
    ipph = (ip + 1) / 2
    ipp2 = ip + 2
    idp2 = ido + 2
    nbd  = (ido - 1) / 2
    if (ido == 1) then
       do ik = 1, idl1
          c2(ik,1) = ch2(ik,1)
       end do
    else
       do ik = 1, idl1
          ch2(ik,1) = c2(ik,1)
       end do
       do j = 2, ip
          do k = 1, l1
             ch(1,k,j) = c1(1,k,j)
          end do
       end do
       if (nbd <= l1) then
          is = -ido
          do j = 2, ip
             is   = is + ido
             idij = is
             do i = 3, ido, 2
                idij = idij + 2
                do k = 1, l1
                   ch(i-1,k,j) = wa(idij-1)*c1(i-1,k,j) + wa(idij)*c1(i,k,j)
                   ch(i,k,j)   = wa(idij-1)*c1(i,k,j)   - wa(idij)*c1(i-1,k,j)
                end do
             end do
          end do
       else
          is = -ido
          do j = 2, ip
             is = is + ido
             do k = 1, l1
                idij = is
                do i = 3, ido, 2
                   idij = idij + 2
                   ch(i-1,k,j) = wa(idij-1)*c1(i-1,k,j) + wa(idij)*c1(i,k,j)
                   ch(i,k,j)   = wa(idij-1)*c1(i,k,j)   - wa(idij)*c1(i-1,k,j)
                end do
             end do
          end do
       end if
       if (nbd >= l1) then
          do j = 2, ipph
             jc = ipp2 - j
             do k = 1, l1
                do i = 3, ido, 2
                   c1(i-1,k,j)  = ch(i-1,k,j) + ch(i-1,k,jc)
                   c1(i-1,k,jc) = ch(i,k,j)   - ch(i,k,jc)
                   c1(i,k,j)    = ch(i,k,j)   + ch(i,k,jc)
                   c1(i,k,jc)   = ch(i-1,k,jc)- ch(i-1,k,j)
                end do
             end do
          end do
       else
          do j = 2, ipph
             jc = ipp2 - j
             do i = 3, ido, 2
                do k = 1, l1
                   c1(i-1,k,j)  = ch(i-1,k,j) + ch(i-1,k,jc)
                   c1(i-1,k,jc) = ch(i,k,j)   - ch(i,k,jc)
                   c1(i,k,j)    = ch(i,k,j)   + ch(i,k,jc)
                   c1(i,k,jc)   = ch(i-1,k,jc)- ch(i-1,k,j)
                end do
             end do
          end do
       end if
    end if
    do j = 2, ipph
       jc = ipp2 - j
       do k = 1, l1
          c1(1,k,j)  = ch(1,k,j)  + ch(1,k,jc)
          c1(1,k,jc) = ch(1,k,jc) - ch(1,k,j)
       end do
    end do

    ar1 = 1.0_r_kind
    ai1 = 0.0_r_kind
    do l = 2, ipph
       lc   = ipp2 - l
       ar1h = dcp*ar1 - dsp*ai1
       ai1  = dcp*ai1 + dsp*ar1
       ar1  = ar1h
       do ik = 1, idl1
          ch2(ik,l)  = c2(ik,1) + ar1*c2(ik,2)
          ch2(ik,lc) = ai1*c2(ik,ip)
       end do
       dc2 = ar1; ds2 = ai1; ar2 = ar1; ai2 = ai1
       do j = 3, ipph
          jc   = ipp2 - j
          ar2h = dc2*ar2 - ds2*ai2
          ai2  = dc2*ai2 + ds2*ar2
          ar2  = ar2h
          do ik = 1, idl1
             ch2(ik,l)  = ch2(ik,l)  + ar2*c2(ik,j)
             ch2(ik,lc) = ch2(ik,lc) + ai2*c2(ik,jc)
          end do
       end do
    end do
    do j = 2, ipph
       do ik = 1, idl1
          ch2(ik,1) = ch2(ik,1) + c2(ik,j)
       end do
    end do

    if (ido >= l1) then
       do k = 1, l1
          do i = 1, ido
             cc(i,1,k) = ch(i,k,1)
          end do
       end do
    else
       do i = 1, ido
          do k = 1, l1
             cc(i,1,k) = ch(i,k,1)
          end do
       end do
    end if
    do j = 2, ipph
       jc = ipp2 - j
       j2 = j + j
       do k = 1, l1
          cc(ido,j2-2,k) = ch(1,k,j)
          cc(1,j2-1,k)   = ch(1,k,jc)
       end do
    end do
    if (ido == 1) return
    if (nbd >= l1) then
       do j = 2, ipph
          jc = ipp2 - j
          j2 = j + j
          do k = 1, l1
             do i = 3, ido, 2
                ic = idp2 - i
                cc(i-1,j2-1,k)  = ch(i-1,k,j) + ch(i-1,k,jc)
                cc(ic-1,j2-2,k) = ch(i-1,k,j) - ch(i-1,k,jc)
                cc(i,j2-1,k)    = ch(i,k,j)   + ch(i,k,jc)
                cc(ic,j2-2,k)   = ch(i,k,jc)  - ch(i,k,j)
             end do
          end do
       end do
    else
       do j = 2, ipph
          jc = ipp2 - j
          j2 = j + j
          do i = 3, ido, 2
             ic = idp2 - i
             do k = 1, l1
                cc(i-1,j2-1,k)  = ch(i-1,k,j) + ch(i-1,k,jc)
                cc(ic-1,j2-2,k) = ch(i-1,k,j) - ch(i-1,k,jc)
                cc(i,j2-1,k)    = ch(i,k,j)   + ch(i,k,jc)
                cc(ic,j2-2,k)   = ch(i,k,jc)  - ch(i,k,j)
             end do
          end do
       end do
    end if
  end subroutine radfg

end module portable_fftpack_mod
