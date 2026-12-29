program numerov_spinorbit
    implicit none

    integer, parameter :: nsys=2, nmax=3200, lmax=15
    integer :: i, j, l, ich
    integer :: A(nsys), Z(nsys)

    character(len=8) :: cible(nsys)
    character(len=2) :: lstr
    character(len=5) :: channel
    character(len=80) :: filename

    real(8) :: V0(nsys), W(nsys), Vso(nsys)
    real(8) :: Elab(nsys), Ecm(nsys)
    real(8) :: mp, mN, mu, hbarc, e2, alpha
    real(8) :: r0, a0, ri, ai, rc0
    real(8) :: rso0, aso
    real(8) :: rayonN, rayonI, rayonC, rayonSO
    real(8) :: dr, r
    real(8) :: Vn, Vc, Vimag, f, fi
    real(8) :: fso, dfso, d2fso
    real(8) :: fso0, dfso0, d2fso0
    real(8) :: Ureal, Uimag, Uso
    real(8) :: eigenvalue, Cso
    real(8) :: qminus1, bcoef

    complex(8) :: Qbase(0:nmax), Q(0:nmax)
    complex(8) :: u(0:nmax), denom
    complex(8) :: qzero, ccoef

    ! Nuclei
    cible(1) = '14N'
    cible(2) = '16O'

    A = [14, 16]
    Z = [7, 8]

    ! Central optical potential: NASA Table II
    V0 = [48.0d0, 47.2d0]
    W  = [4.37d0, 4.94d0]

    r0 = 1.19d0
    a0 = 0.70d0
    ri = 1.25d0
    ai = 0.64d0
    rc0 = 1.19d0

    ! Spin-orbit parameters: NASA Table II
    Vso = [6.02d0, 1.10d0]
    rso0 = 1.05d0
    aso = 0.55d0

    ! Physical constants
    Elab = [21.02d0, 20.93d0]
    mp = 938.272d0
    hbarc = 197.327d0
    e2 = 1.439964d0

    dr = 0.00625d0
    alpha = 2.0d0*mp/(hbarc**2)

    do i = 1, nsys

        Ecm(i) = Elab(i)*dble(A(i))/dble(A(i)+1)

        mN = dble(A(i))*931.494d0
        mu = mp*mN/(mp+mN)
        alpha = 2.0d0*mu/(hbarc**2)

        rayonN = r0*dble(A(i))**(1.0d0/3.0d0)
        rayonI = ri*dble(A(i))**(1.0d0/3.0d0)
        rayonC = rc0*dble(A(i))**(1.0d0/3.0d0)
        rayonSO = rso0*dble(A(i))**(1.0d0/3.0d0)

        ! Build central potential
        do j = 0, nmax

            r = dble(j)*dr

            f = 1.0d0/(1.0d0+exp((r-rayonN)/a0))
            Vn = -V0(i)*f

            if (r <= rayonC) then
                Vc = (dble(Z(i))*e2/(2.0d0*rayonC))* &
                     (3.0d0-(r/rayonC)**2)
            else
                Vc = dble(Z(i))*e2/r
            end if

            fi = 1.0d0/(1.0d0+exp((r-rayonI)/ai))
            Vimag = -4.0d0*W(i)*fi*(1.0d0-fi)

            Ureal = Vn+Vc
            Uimag = Vimag

            Qbase(j) = alpha*cmplx(Ecm(i)-Ureal, &
                                   -Uimag, kind=8)
        end do

        ! Spin-orbit Woods-Saxon derivative at the origin
        fso0 = 1.0d0/(1.0d0+exp(-rayonSO/aso))
        dfso0 = -fso0*(1.0d0-fso0)/aso
        d2fso0 = fso0*(1.0d0-fso0)*(1.0d0-2.0d0*fso0) &
                 /(aso**2)

        print *, '======================================'
        print *, 'Nucleus: ', trim(cible(i))
        print *, 'Ecm = ', Ecm(i), ' MeV'
        print *, 'Vso = ', Vso(i), ' MeV'

        ! Partial waves and spin-orbit channels
        do l = 0, lmax

            write(lstr,'(I2.2)') l

            do ich = 1, 2

                if (ich == 1) then
                    channel = 'plus'
                    eigenvalue = dble(l)
                else
                    if (l == 0) cycle
                    channel = 'minus'
                    eigenvalue = -dble(l+1)
                end if

                ! Thomas spin-orbit coefficient
                Cso = (hbarc/139.57d0)**2 &
                      *Vso(i)*eigenvalue

                ! Frobenius expansion near r=0
                qminus1 = -alpha*Cso*dfso0
                qzero = Qbase(0)-alpha*Cso*d2fso0

                bcoef = -qminus1/(2.0d0*dble(l+1))
                ccoef = -(qminus1*bcoef+qzero) / &
                        (2.0d0*dble(2*l+3))

                ! Construct radial equation
                Q(0) = cmplx(0.0d0,0.0d0,kind=8)

                do j = 1, nmax

                    r = dble(j)*dr

                    fso = 1.0d0/(1.0d0+ &
                          exp((r-rayonSO)/aso))

                    dfso = -fso*(1.0d0-fso)/aso

                    Uso = (hbarc/139.57d0)**2 &
                          *Vso(i)*(dfso/r)*eigenvalue

                    Q(j) = Qbase(j)-alpha*Uso &
                           -dble(l*(l+1))/(r**2)
                end do

                ! Initial conditions
                u(0) = cmplx(0.0d0,0.0d0,kind=8)

                u(1) = dr**(l+1)*( &
                       cmplx(1.0d0,0.0d0,kind=8) &
                       +bcoef*dr+ccoef*dr**2)

                u(2) = (2.0d0*dr)**(l+1)*( &
                       cmplx(1.0d0,0.0d0,kind=8) &
                       +bcoef*(2.0d0*dr) &
                       +ccoef*(2.0d0*dr)**2)

                ! Numerov integration
                do j = 2, nmax-1

                    denom = cmplx(1.0d0,0.0d0,kind=8) &
                            +(dr**2/12.0d0)*Q(j+1)

                    if (abs(denom) < 1.0d-12) then
                        print *, 'Numerov denominator error'
                        stop
                    end if

                    u(j+1) = ( &
                        2.0d0*(1.0d0-5.0d0*dr**2*Q(j)/12.0d0)*u(j) &
                        -(1.0d0+dr**2*Q(j-1)/12.0d0)*u(j-1) &
                        )/denom
                end do

                ! Save wave function
                filename = 'spin_wave_'//trim(cible(i))// &
                           '_l'//trim(lstr)//'_'// &
                           trim(channel)//'.dat'

                open(unit=20,file=trim(filename), &
                     status='replace',action='write')

                write(20,'(A)') '# r(fm) Re_u Im_u Module_u'

                do j = 0, nmax
                    r = dble(j)*dr
                    write(20,'(4ES20.10)') r, &
                        real(u(j),kind=8), &
                        aimag(u(j)),abs(u(j))
                end do

                close(20)

                print *, 'l = ', l, ' channel = ', &
                         trim(channel), ' file = ', &
                         trim(filename)

            end do
        end do

        print *, 'Calculation completed for ', trim(cible(i))
    end do

    print *, 'All Spin-Orbit calculations completed.'

end program numerov_spinorbit
