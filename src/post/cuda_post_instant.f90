module cuda_post_instant
    ! use debug
    use global
    use mpi_subdomain , only : n1sub, n2sub, n3sub, n1msub, n2msub, n3msub
    use cuda_subdomain
    use cuda_post     , only : xyzrank, calc_Ug, calc_Vg, calc_Wg, calc_C2g
    use cuda_post     , only : firstprint_2d_xy, firstprint_2d_xz, firstprint_2d_yz, firstprint_2d_h, firstprint_3d, firstprint_3d_Q, firstprint_3d_div, firstprint_3d_nut
    implicit none

contains
        
    subroutine cuda_post_instant_q(U_d, V_d, W_d)
        use cuda_post     , only : Q
        use mpi_subdomain , only : mpi_subdomain_ghostcell_update_real
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use mpi
        implicit none

        real(rp), device, dimension( 0:, 0:, 0:), intent(in) :: U_d, V_d, W_d
        real(rp) :: u1,v1,w1,u2,v2,w2
        real(rp) :: DV1DX1, DV1DX2, DV1DX3, DV2DX1, DV2DX2, DV2DX3, DV3DX1, DV3DX2, DV3DX3
        real(rp) :: omega, strain_rate

        integer :: i,j,k,im,ip,jm,jp,km,kp

        !$acc parallel loop collapse(3) &
        !$acc& private(kp,km,jp,jm,ip,im) &
        !$acc& private(DV1DX1,DV1DX2,DV1DX3) &
        !$acc& private(DV2DX1,DV2DX2,DV2DX3) &
        !$acc& private(DV3DX1,DV3DX2,DV3DX3) &
        !$acc& private(u1,u2,v1,v2,w1,w2) &
        !$acc& private(omega,strain_rate) &
        !$acc& copyout(q)
        do k=1,n3sub-1
        do j=1,n2sub-1
        do i=1,n1sub-1
            km=k-1; kp=k+1;
            jm=j-1; jp=j+1;
            im=i-1; ip=i+1;

            ! YMG : Cell center Qisosurface grid
            DV1DX1= ( U_d(ip,j ,k )-U_d(i ,j ,k ) )/dx1_d(i)
            DV2DX2= ( V_d(i ,jp,k )-V_d(i ,j ,k ) )/dx2_d(j)
            DV3DX3= ( W_d(i ,j ,kp)-W_d(i ,j ,k ) )/dx3_d(k)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j ,k) + dmx1_d(ip)*U_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,jm,k) + dmx1_d(ip)*U_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,jp,k) + dmx1_d(ip)*U_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j ,k) + dmx1_d(ip)*U_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            DV1DX2=(u2-u1)/dx2_d(j)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,k ) + dmx1_d(ip)*U_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,km) + dmx1_d(ip)*U_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,kp) + dmx1_d(ip)*U_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,k ) + dmx1_d(ip)*U_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            DV1DX3= (u2-u1)/dx3_d(k)

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i ,jp,k) + dmx2_d(jp)*V_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(im,jp,k) + dmx2_d(jp)*V_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(ip,jp,k) + dmx2_d(jp)*V_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i ,jp,k) + dmx2_d(jp)*V_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)
            DV2DX1= (v2-v1)/dx1_d(i)

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,k ) + dmx2_d(jp)*V_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,km) + dmx2_d(jp)*V_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,kp) + dmx2_d(jp)*V_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,k ) + dmx2_d(jp)*V_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            DV2DX3= (v2-v1)/dx3_d(k)

            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i ,j,kp) + dmx3_d(kp)*W_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(im,j,kp) + dmx3_d(kp)*W_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(ip,j,kp) + dmx3_d(kp)*W_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i ,j,kp) + dmx3_d(kp)*W_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)             
            DV3DX1= (w2-w1)/dx1_d(i)

            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,j ,kp) + dmx3_d(kp)*W_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,jm,kp) + dmx3_d(kp)*W_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,jp,kp) + dmx3_d(kp)*W_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,j ,kp) + dmx3_d(kp)*W_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            DV3DX2= (w2-w1)/dx2_d(j)

            omega = real(2.0,rp)*((real(0.5,rp)*(DV2DX1-DV1DX2))**real(2.0,rp)) + &
                    real(2.0,rp)*((real(0.5,rp)*(DV1DX3-DV3DX1))**real(2.0,rp)) + &
                    real(2.0,rp)*((real(0.5,rp)*(DV3DX2-DV2DX3))**real(2.0,rp))

            strain_rate = ((DV1DX1)**real(2.0,rp)) + ((DV2DX2)**real(2.0,rp)) + ((DV3DX3)**real(2.0,rp)) + &
                        real(2.0,rp)*((real(0.5,rp)*(DV1DX2+DV2DX1))**real(2.0,rp)) + &
                        real(2.0,rp)*((real(0.5,rp)*(DV1DX3+DV3DX1))**real(2.0,rp)) + &
                        real(2.0,rp)*((real(0.5,rp)*(DV2DX3+DV3DX2))**real(2.0,rp))

            Q(i,j,k) = real(0.5,rp) * ( omega - strain_rate )
        enddo
        enddo
        enddo
        !$acc end parallel

        call mpi_subdomain_ghostcell_update_real(Q)
    end subroutine cuda_post_instant_q

    subroutine cuda_post_instant_lambda2(U_d, V_d, W_d) !(Jeong & Hussain)
        use cuda_post, only : lambda2 
        use mpi_subdomain, only : mpi_subdomain_ghostcell_update_real
        use cuda_subdomain, only : dx1_d, dx2_d, dx3_d, dmx1_d, dmx2_d, dmx3_d
        use mpi
        implicit none
      
        ! 입력 속도 필드 (global device 배열, 경계 포함)
        real(rp), device, dimension(0:,0:,0:), intent(in) :: U_d, V_d, W_d
        real(rp) :: u1,v1,w1,u2,v2,w2
        real(rp) :: DV1DX1, DV1DX2, DV1DX3, DV2DX1, DV2DX2, DV2DX3, DV3DX1, DV3DX2, DV3DX3
        real(rp) :: S11, S22, S33, S12, S13, S23
        real(rp) :: O12, O13, O23
        real(rp) :: M11, M22, M33, M12, M13, M23
        real(rp) :: I1, I2, temp_val, lam2_val
        integer :: i, j, k, im, ip, jm, jp, km, kp
      
        integer :: n1sub, n2sub, n3sub
      
        !$acc parallel loop collapse(3) &
        !$acc& private(i,j,k,im,ip,jm,jp,km,kp, DV1DX1,DV2DX2,DV3DX3) &
        !$acc& private(DV1DX1,DV1DX2,DV1DX3) &
        !$acc& private(DV2DX1,DV2DX2,DV2DX3) &
        !$acc& private(DV3DX1,DV3DX2,DV3DX3) &
        !$acc& private(u1,u2,v1,v2,w1,w2,S11,S22,S33,S12,S13,S23) &
        !$acc& private(O12,O13,O23, M11,M22,M33,M12,M13,M23, I1,I2,temp_val, lam2_val)
        do k = 1, n3msub
        do j = 1, n2msub
        do i = 1, n1msub
            im = i - 1; ip = i + 1
            jm = j - 1; jp = j + 1
            km = k - 1; kp = k + 1
    
            ! Compute diagonal gradients by simple finite difference
            DV1DX1= ( U_d(ip,j ,k )-U_d(i ,j ,k ) )/dx1_d(i)
            DV2DX2= ( V_d(i ,jp,k )-V_d(i ,j ,k ) )/dx2_d(j)
            DV3DX3= ( W_d(i ,j ,kp)-W_d(i ,j ,k ) )/dx3_d(k)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j ,k) + dmx1_d(ip)*U_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,jm,k) + dmx1_d(ip)*U_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,jp,k) + dmx1_d(ip)*U_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j ,k) + dmx1_d(ip)*U_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            DV1DX2=(u2-u1)/dx2_d(j)

            u1= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,k ) + dmx1_d(ip)*U_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,km) + dmx1_d(ip)*U_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            u2= ( real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,kp) + dmx1_d(ip)*U_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx1_d(i)*( dmx1_d(i)*U_d(ip,j,k ) + dmx1_d(ip)*U_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            DV1DX3= (u2-u1)/dx3_d(k)

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i ,jp,k) + dmx2_d(jp)*V_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(im,jp,k) + dmx2_d(jp)*V_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(ip,jp,k) + dmx2_d(jp)*V_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i ,jp,k) + dmx2_d(jp)*V_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)
            DV2DX1= (v2-v1)/dx1_d(i)

            v1= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,k ) + dmx2_d(jp)*V_d(i,j,k ) )*real(0.5,rp)*dx3_d(km) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,km) + dmx2_d(jp)*V_d(i,j,km) )*real(0.5,rp)*dx3_d(k ) )/dmx3_d(k )
            v2= ( real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,kp) + dmx2_d(jp)*V_d(i,j,kp) )*real(0.5,rp)*dx3_d(k ) + &
                & real(0.5,rp)/dx2_d(j)*( dmx2_d(j)*V_d(i,jp,k ) + dmx2_d(jp)*V_d(i,j,k ) )*real(0.5,rp)*dx3_d(kp) )/dmx3_d(kp)
            DV2DX3= (v2-v1)/dx3_d(k)

            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i ,j,kp) + dmx3_d(kp)*W_d(i ,j,k) )*real(0.5,rp)*dx1_d(im) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(im,j,kp) + dmx3_d(kp)*W_d(im,j,k) )*real(0.5,rp)*dx1_d(i ) )/dmx1_d(i )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(ip,j,kp) + dmx3_d(kp)*W_d(ip,j,k) )*real(0.5,rp)*dx1_d(i ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i ,j,kp) + dmx3_d(kp)*W_d(i ,j,k) )*real(0.5,rp)*dx1_d(ip) )/dmx1_d(ip)             
            DV3DX1= (w2-w1)/dx1_d(i)

            w1= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,j ,kp) + dmx3_d(kp)*W_d(i,j ,k) )*real(0.5,rp)*dx2_d(jm) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,jm,kp) + dmx3_d(kp)*W_d(i,jm,k) )*real(0.5,rp)*dx2_d(j ) )/dmx2_d(j )
            w2= ( real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,jp,kp) + dmx3_d(kp)*W_d(i,jp,k) )*real(0.5,rp)*dx2_d(j ) + &
                & real(0.5,rp)/dx3_d(k)*( dmx3_d(k)*W_d(i,j ,kp) + dmx3_d(kp)*W_d(i,j ,k) )*real(0.5,rp)*dx2_d(jp) )/dmx2_d(jp)
            DV3DX2= (w2-w1)/dx2_d(j)
    
            ! Compute symmetric strain rate tensor S = 0.5*(grad + grad^T)
            S11 = DV1DX1
            S22 = DV2DX2
            S33 = DV3DX3
            S12 = real(0.5,rp)*(DV1DX2 + DV2DX1)
            S13 = real(0.5,rp)*(DV1DX3 + DV3DX1)
            S23 = real(0.5,rp)*(DV2DX3 + DV3DX2)
    
            ! Compute antisymmetric rotation tensor Ω = 0.5*(grad - grad^T)
            O12 = real(0.5,rp)*(DV2DX1 - DV1DX2)
            O13 = real(0.5,rp)*(DV3DX1 - DV1DX3)
            O23 = real(0.5,rp)*(DV3DX2 - DV2DX3)
    
            ! Compute M = S^2 + Ω^2 (only diagonal and off-diagonal elements needed for invariants)
            M11 = S11*S11 + S12*S12 + S13*S13 + O12*O12 - O13*O13
            M22 = S12*S12 + S22*S22 + S23*S23 + O12*O12 - O23*O23
            M33 = S13*S13 + S23*S23 + S33*S33 + O13*O13 - O23*O23
    
            M12 = S11*S12 + S12*S22 + S13*S23 - O13*O23
            M13 = S11*S13 + S12*S23 + S13*S33  ! (Ω terms cancel approximately)
            M23 = S12*S13 + S22*S23 + S23*S33 - O12*O13
    
            ! Compute invariants of M
            I1 = M11 + M22 + M33
            temp_val = M11*M11 + M22*M22 + M33*M33 + real(2.0,rp)*(M12*M12 + M13*M13 + M23*M23)
            I2 = real(0.5,rp)*(I1*I1 - temp_val)
    
            ! Compute lambda2 with clamping to avoid negative sqrt argument
            temp_val = (real(0.5, rp)*I1)**2 - I2
            if (temp_val .LE. real(1e-15, rp)) then
                temp_val = real(0.0, rp)
            endif
            lam2_val = real(0.5, rp)*I1 - sqrt(temp_val)
    
            lambda2(i,j,k) = lam2_val
        end do
        end do
        end do
        !$acc end parallel
      
        call mpi_subdomain_ghostcell_update_real(lambda2)
    end subroutine cuda_post_instant_lambda2
      
    subroutine cuda_post_instant_2d_fileout(U,V,W,P,T,Q,H,timestep)
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology,  only : myrank, comm_1d_x1, comm_1d_x2, comm_1d_x3
        use mpi
        implicit none
      
        integer, intent(in) :: timestep
        real(rp), dimension(0:,0:,0:) :: U, V, W, P, T, Q
        integer, dimension(-1:,-1:,-1:) :: H
      
        character(len=22) :: filename_instantfieldXY, filename_instantfieldXZ, filename_instantfieldYZ
        ! character(len=21) :: filename_instantfieldH
        integer :: i, im, j, jm, k, km, Hg
        real(rp) :: Ug, Vg, Wg, Pg, Tg

        ! Define range
        filename_instantfieldXY = 'Output_instantfield_XY'
        filename_instantfieldXZ = 'Output_instantfield_XZ'
        filename_instantfieldYZ = 'Output_instantfield_YZ'
      
        !===================================================
        ! 1. X-Y 평면 출력 (z = n3msub/2)
        !===================================================
        if (comm_1d_x3%myrank == 0) then
            k = n3msub / 2
            open(unit=myrank, file=trim(dir_instantfield)//filename_instantfieldXY//xyzrank//'.plt', position='append')
            if (firstprint_2d_xy) then
            write(myrank, '(A)') 'VARIABLES="X","Y","Z","H","U","V","W","P","T"'
            ! zone line: zone t="timestep" i=n1sub j=n2sub k=1
            write(myrank, '(A,I0,A,I0,A,I0,A,I0)') 'zone t="', timestep, '" i=', n1sub, ' j=', n2sub, ' k=', 1
            write(myrank, '(A,I0)') 'STRANDID= ', timestep
            write(myrank, '(A,F12.4)') 'SOLUTIONTIME= ', time
            do j = 1, n2sub
            do i = 1, n1sub
                im = i - 1; jm = j - 1; km = k - 1
                Ug = calc_Ug(U, i, j, k, jm, km)
                Vg = calc_Vg(V, i, j, k, km, im)
                Wg = calc_Wg(W, i, j, k, im, jm)
                Pg = calc_C2g(P, i, j, k, im, jm, km)
                Tg = calc_C2g(T, i, j, k, im, jm, km)
                Hg = H(i, j, k)
                write(myrank, '(3(E11.4,1x),I2,1x,5(E11.4,1x))') x1(i), x2(j), x3(k), Hg, Ug, Vg, Wg, Pg, Tg
            end do
            end do
            firstprint_2d_xy = .false.
            else
            write(myrank, '(A,I0,A,I0,A,I0,A,I0)') 'zone t="', timestep, '" i=', n1sub, ' j=', n2sub, ' k=', 1
            write(myrank, '(A)') 'VARSHARELIST= ([1-4]=1)'
            write(myrank, '(A,I0)') 'STRANDID= ', timestep
            write(myrank, '(A,F12.4)') 'SOLUTIONTIME= ', time
            do j = 1, n2sub
            do i = 1, n1sub
                im = i - 1; jm = j - 1; km = k - 1
                Ug = calc_Ug(U, i, j, k, jm, km)
                Vg = calc_Vg(V, i, j, k, km, im)
                Wg = calc_Wg(W, i, j, k, im, jm)
                Pg = calc_C2g(P, i, j, k, im, jm, km)
                Tg = calc_C2g(T, i, j, k, im, jm, km)
                write(myrank, '(5(E11.4,1x))') Ug, Vg, Wg, Pg, Tg
            end do
            end do
            endif
            close(myrank)
        endif

        !===================================================
        ! 2. X-Z 평면 출력 (y = n2msub/2)
        !===================================================
        if (comm_1d_x2%myrank == 0) then
            j = n2msub / 2
            open(unit=myrank, file=trim(dir_instantfield)//filename_instantfieldXZ//xyzrank//'.plt', position='append')
            if (firstprint_2d_xz) then
            write(myrank, '(A)') 'VARIABLES="X","Y","Z","H","U","V","W","P","T"'
            write(myrank, '(A,I0,A,I0,A,I0,A,I0)') 'zone t="', timestep, '" i=', n1sub, ' j=', 1, ' k=', n3sub
            write(myrank, '(A,I0)') 'STRANDID= ', timestep
            write(myrank, '(A,F12.4)') 'SOLUTIONTIME= ', time
            do k = 1, n3sub
            do i = 1, n1sub
                im = i - 1; jm = j - 1; km = k - 1
                Ug = calc_Ug(U, i, j, k, jm, km)
                Vg = calc_Vg(V, i, j, k, km, im)
                Wg = calc_Wg(W, i, j, k, im, jm)
                Pg = calc_C2g(P, i, j, k, im, jm, km)
                Tg = calc_C2g(T, i, j, k, im, jm, km)
                Hg = H(i, j, k)
                write(myrank, '(3(E11.4,1x),I2,1x,5(E11.4,1x))') x1(i), x2(j), x3(k), Hg, Ug, Vg, Wg, Pg, Tg
            end do
            end do
            firstprint_2d_xz = .false.
            else
            write(myrank, '(A,I0,A,I0,A,I0,A,I0)') 'zone t="', timestep, '" i=', n1sub, ' j=', 1, ' k=', n3sub
            write(myrank, '(A)') 'VARSHARELIST= ([1-4]=1)'
            write(myrank, '(A,I0)') 'STRANDID= ', timestep
            write(myrank, '(A,F12.4)') 'SOLUTIONTIME= ', time
            do k = 1, n3sub
            do i = 1, n1sub
                im = i - 1; jm = j - 1; km = k - 1
                Ug = calc_Ug(U, i, j, k, jm, km)
                Vg = calc_Vg(V, i, j, k, km, im)
                Wg = calc_Wg(W, i, j, k, im, jm)
                Pg = calc_C2g(P, i, j, k, im, jm, km)
                Tg = calc_C2g(T, i, j, k, im, jm, km)
                write(myrank, '(5(E11.4,1x))') Ug, Vg, Wg, Pg, Tg
            end do
            end do
            endif
            close(myrank)
        endif

        !===================================================
        ! 3. Y-Z 평면 출력 (x = n1msub/2)
        !===================================================
        if (comm_1d_x1%myrank == 0) then
            i = n1msub / 2
            open(unit=myrank, file=trim(dir_instantfield)//filename_instantfieldYZ//xyzrank//'.plt', position='append')
            if (firstprint_2d_yz) then
            write(myrank, '(A)') 'VARIABLES="X","Y","Z","H","U","V","W","P","T"'
            write(myrank, '(A,I0,A,I0,A,I0,A,I0)') 'zone t="', timestep, '" i=', 1, ' j=', n2sub, ' k=', n3sub
            write(myrank, '(A,I0)') 'STRANDID= ', timestep
            write(myrank, '(A,F12.4)') 'SOLUTIONTIME= ', time
            do k = 1, n3sub
            do j = 1, n2sub
                im = i - 1; jm = j - 1; km = k - 1
                Ug = calc_Ug(U, i, j, k, jm, km)
                Vg = calc_Vg(V, i, j, k, km, im)
                Wg = calc_Wg(W, i, j, k, im, jm)
                Pg = calc_C2g(P, i, j, k, im, jm, km)
                Tg = calc_C2g(T, i, j, k, im, jm, km)
                Hg = H(i, j, k)
                write(myrank, '(3(E11.4,1x),I2,1x,5(E11.4,1x))') x1(i), x2(j), x3(k), Hg, Ug, Vg, Wg, Pg, Tg
                end do
            end do
            firstprint_2d_yz = .false.
            else
            write(myrank, '(A,I0,A,I0,A,I0,A,I0)') 'zone t="', timestep, '" i=', 1, ' j=', n2sub, ' k=', n3sub
            write(myrank, '(A)') 'VARSHARELIST= ([1-4]=1)'
            write(myrank, '(A,I0)') 'STRANDID= ', timestep
            write(myrank, '(A,F12.4)') 'SOLUTIONTIME= ', time
            do k = 1, n3sub
            do j = 1, n2sub
                im = i - 1; jm = j - 1; km = k - 1
                Ug = calc_Ug(U, i, j, k, jm, km)
                Vg = calc_Vg(V, i, j, k, km, im)
                Wg = calc_Wg(W, i, j, k, im, jm)
                Pg = calc_C2g(P, i, j, k, im, jm, km)
                Tg = calc_C2g(T, i, j, k, im, jm, km)
                write(myrank, '(5(E11.4,1x))') Ug, Vg, Wg, Pg, Tg
                end do
            end do
            endif
            close(myrank)
        endif

    end subroutine cuda_post_instant_2d_fileout

    subroutine cuda_post_instant_3d_fileout(U,V,W,P,T,Q,C,H,timestep)
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank, comm_1d_x1, comm_1d_x2, comm_1d_x3
        use mpi
        implicit none
        real(rp),         dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub         ) :: U,V,W,P,T,Q
        real(rp), target, dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub  , 1:Nps) :: C
        integer ,         dimension(-1:n1sub+1, -1:n2sub+1, -1:n3sub+1       ) :: H
        real(rp), pointer, dimension(:,:,:) :: C_ptr
        integer  :: timestep, Hg
        real(rp) :: ug,vg,wg,tg,pg,qg,cg
        character(len=22) :: filename_instantfield3D

        integer :: stride_i, stride_j, stride_k

        integer :: onebyone, ierr
        integer :: i,j,k,im,jm,km

        filename_instantfield3D='Output_instantfield_3D'

        stride_i = stride_3D
        stride_j = stride_3D
        stride_k = stride_3D

        C_ptr(0:n1sub,0:n2sub,0:n3sub) => C(:,:,:,1)

        open(unit=myrank,file=trim(dir_instantfield)//filename_instantfield3D//xyzrank//'.plt', position='append')
            if(firstprint_3d) then
                write(myrank,*) 'VARIABLES="X","Y","Z","H","U","V","W","P","T","C","Q"'  !--
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1sub-1)/stride_i+1,'j=',(n2sub-1)/stride_j+1,'k=',(n3sub-1)/stride_k+1
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time

                do k=1, n3sub, stride_k
                do j=1, n2sub, stride_j
                do i=1, n1sub, stride_i
                    im = i-1 ; jm = j-1; km = k-1;

                    Ug = calc_Ug (U, i, j, k, jm, km)
                    Vg = calc_Vg (V, i, j, k, km, im)
                    Wg = calc_Wg (W, i, j, k, im, jm)
                    Tg = calc_C2g(T, i, j, k, im, jm, km)
                    Cg = calc_C2g(C_ptr, i, j, k, im, jm, km)
                    Pg = calc_C2g(P, i, j, k, im, jm, km)
                    Qg = calc_C2g(Q, i, j, k, im, jm, km)
                    Hg     =H(i,j,k)

                    write(myrank,'(3(E11.4,1x),I2,1x,7(E11.4,1x))') x1(i),x2(j),x3(k), Hg, ug, vg, wg, pg, tg, cg, qg
                enddo
                enddo
                enddo

                firstprint_3d=.false.
            else
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1sub-1)/stride_i+1,'j=',(n2sub-1)/stride_j+1,'k=',(n3sub-1)/stride_k+1
                write(myrank,*) 'VARSHARELIST= ([1-4]=1)'
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time
                do k=1, n3sub, stride_k
                do j=1, n2sub, stride_j
                do i=1, n1sub, stride_i
                    im = i-1 ; jm = j-1; km = k-1;
                    
                    Ug = calc_Ug (U, i, j, k, jm, km)
                    Vg = calc_Vg (V, i, j, k, km, im)
                    Wg = calc_Wg (W, i, j, k, im, jm)
                    Tg = calc_C2g(T, i, j, k, im, jm, km)
                    Cg = calc_C2g(C_ptr, i, j, k, im, jm, km)
                    Pg = calc_C2g(P, i, j, k, im, jm, km)
                    Qg = calc_C2g(Q, i, j, k, im, jm, km)

                    write(myrank,'(7(E11.4,1x))')  ug, vg, wg, pg, tg, cg, qg
                enddo
                enddo
                enddo

            endif
        close(myrank)

        nullify(C_ptr)

    end subroutine cuda_post_instant_3d_fileout

    subroutine cuda_post_instant_3d_div_fileout(U,V,W,H,timestep)
        use mpi_subdomain,  only : x1, x2, x3, dx1, dx2, dx3, dmx1, dmx2, dmx3
        use mpi_topology , only : myrank, comm_1d_x1, comm_1d_x2, comm_1d_x3
        use mpi
        implicit none
        integer :: timestep
        real(rp), dimension( 0:,  0:,  0:) :: U,V,W
        integer , dimension(-1:, -1:, -1:) :: H
        integer  :: Hg, H_sum
        real(rp) :: x1g,x2g,x3g
        real(rp) :: u1,v1,w1
        real(rp) :: u2,v2,w2
        real(rp) :: divx, divy, divz, div
        character(len=18) :: filename_divfield3D

        integer :: stride_i, stride_j, stride_k

        integer :: i,j,k,onebyone,ierr

        filename_divfield3D='Output_divfield_3D'

        stride_i = stride_3D
        stride_j = stride_3D
        stride_k = stride_3D

        open(unit=myrank,file=trim(dir_instantfield)//filename_divfield3D//xyzrank//'.plt', position='append')
            if(firstprint_3d_div) then
                write(myrank,*) 'VARIABLES="X","Y","Z","C","div"'  !--
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1sub-1)/stride_i,'j=',(n2sub-1)/stride_j,'k=',(n3sub-1)/stride_k
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time

                do k=1, n3sub-1, stride_k
                do j=1, n2sub-1, stride_j
                do i=1, n1sub-1, stride_i
                    x1g = x1(i) + real(0.5,rp) * dx1(i)
                    x2g = x2(j) + real(0.5,rp) * dx2(j)
                    x3g = x3(k) + real(0.5,rp) * dx3(k)
                    Hg = H(i,j,k)! H point is different. It is just for reference. Please consider.
                    u1  = U(i,j,k); u2  = U(i+1,j,k); divx = (u2-u1)/dx1(i)
                    v1  = V(i,j,k); v2  = V(i,j+1,k); divy = (v2-v1)/dx2(j)
                    w1  = W(i,j,k); w2  = W(i,j,k+1); divz = (w2-w1)/dx3(k)
                    H_sum = H(i ,j ,k ) + H(i ,j+1,k ) + H(i ,j ,k+1) + H(i ,j+1,k+1) + H(i+1,j ,k ) + H(i+1,j+1,k ) + H(i+1,j ,k+1) + H(i+1,j+1,k+1)
                    
                    div  = divx + divy + divz

                    if(MOD(H_sum,10).le.4 ) then
                        div = real(0.0,rp)
                    endif

                    write(myrank,'(3(E12.4,1x),1(I2,1x),1(E12.4,1x))') x1g, x2g, x3g, Hg, div
                enddo
                enddo
                enddo
                firstprint_3d_div=.false.
            else
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1sub-1)/stride_i,'j=',(n2sub-1)/stride_j,'k=',(n3sub-1)/stride_k
                write(myrank,*) 'VARSHARELIST= ([1-4]=1)'
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time
                do k=1, n3sub-1, stride_k
                do j=1, n2sub-1, stride_j
                do i=1, n1sub-1, stride_i
                    u1  = U(i,j,k); u2  = U(i+1,j,k); divx = (u2-u1)/dx1(i)
                    v1  = V(i,j,k); v2  = V(i,j+1,k); divy = (v2-v1)/dx2(j)
                    w1  = W(i,j,k); w2  = W(i,j,k+1); divz = (w2-w1)/dx3(k)
                    
                    H_sum = H(i ,j ,k ) + H(i ,j+1,k ) + H(i ,j ,k+1) + H(i ,j+1,k+1) + H(i+1,j ,k ) + H(i+1,j+1,k ) + H(i+1,j ,k+1) + H(i+1,j+1,k+1)

                    div  = divx + divy + divz

                    if(MOD(H_sum,10).le.4 ) then
                        div = real(0.0,rp)
                    endif

                    write(myrank,'(1(E12.4,1x))') div
                enddo
                enddo
                enddo
            endif
        close(myrank)

    end subroutine cuda_post_instant_3d_div_fileout

    subroutine cuda_post_instant_3d_vortex_fileout(Q,timestep) 
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank, comm_1d_x1, comm_1d_x2, comm_1d_x3

        use mpi
        implicit none
        real(rp), dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub  ) :: Q
        integer , dimension(-1:n1sub+1, -1:n2sub+1, -1:n3sub+1) :: H
        integer  :: timestep
        real(rp) :: qg
        character(len=512) :: filename_instantfield3D_vortex

        integer :: ierr
        integer :: i,j,k,im,jm,km

        filename_instantfield3D_vortex='Output_instantfield_3D_vortex_'

        open(unit=myrank,file=trim(dir_instantfield)//trim(filename_instantfield3D_vortex)//xyzrank//'.plt', position='append')
            if(firstprint_3d_Q) then
                write(myrank,*) 'VARIABLES="X","Y","Z","Q"'  !--
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1sub-1),'j=',(n2sub-1),'k=',(n3sub-1)
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time

                do k=1, n3sub-1
                do j=1, n2sub-1
                do i=1, n1sub-1
                    im = i-1 ; jm = j-1; km = k-1;
                    Qg = calc_C2g(Q, i, j, k, im, jm, km)

                    write(myrank,'(3(E11.4,1x),1(E11.4,1x))') x1(i),x2(j),x3(k), Qg
                enddo
                enddo
                enddo

                firstprint_3d_Q=.false.
            else
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1sub-1),'j=',(n2sub-1),'k=',(n3sub-1)
                write(myrank,*) 'VARSHARELIST= ([1-3]=1)'
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time
                do k=1, n3sub-1
                do j=1, n2sub-1
                do i=1, n1sub-1
                    im = i-1 ; jm = j-1; km = k-1;
                    Qg = calc_C2g(Q, i, j, k, im, jm, km)

                    write(myrank,'(1(E11.4,1x))')  Qg
                enddo
                enddo
                enddo

            endif
        close(myrank)

    end subroutine cuda_post_instant_3d_vortex_fileout 

    subroutine cuda_post_instant_3d_nut_fileout(Mu_d,timestep)
        use mpi_subdomain, only : x1, x2, x3
        use mpi_topology , only : myrank
        use mpi
        implicit none
        real(rp),device,dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub         ) :: Mu_d
        real(rp), allocatable,dimension(:,:,:) :: Mu_h
        integer  :: timestep
        real(rp) :: nut
        character(len=26) :: filename_instantfield3D

        integer  :: n1s, n1e

        integer :: i,j,k,im,jm,km

        allocate(Mu_h( 0:n1sub  ,  0:n2sub  ,  0:n3sub         ) )
        Mu_h = Mu_d

        filename_instantfield3D='Output_instantfield_3D_nut'

        n1s=int(resolution_x*real(0.0,rp))+1
        n1e=int(resolution_x*real(8.0,rp))+1

        open(unit=myrank,file=trim(dir_instantfield)//filename_instantfield3D//xyzrank//'.plt', position='append')
            if(firstprint_3d_nut) then
                write(myrank,*) 'VARIABLES="X","Y","Z","Nut"'  !--
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1e-n1s)+1,'j=',(n2sub-1)+1,'k=',(n3sub-1)+1
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time

                do k=1, n3sub, 1
                do j=1, n2sub, 1
                do i=n1s, n1e, 1
                    im = i-1 ; jm = j-1; km = k-1;

                    nut = calc_C2g(Mu_h, i, j, k, im, jm, km)
                    nut = nut-1.0d0

                    write(myrank,'(3(E11.4,1x),1x,E16.9)') x1(i),x2(j),x3(k), nut
                enddo
                enddo
                enddo

                firstprint_3d_nut=.false.
            else
                write(myrank,*) 'zone t="',timestep,'"','i=',(n1e-n1s)+1,'j=',(n2sub-1)+1,'k=',(n3sub-1)+1
                write(myrank,*) 'VARSHARELIST= ([1-3]=1)'
                write(myrank,*) 'STRANDID=', timestep
                write(myrank,*) 'SOLUTIONTIME=', time
                do k=1, n3sub, 1
                do j=1, n2sub, 1
                do i=n1s, n1e, 1
                    im = i-1 ; jm = j-1; km = k-1;

                    nut = calc_C2g(Mu_h, i, j, k, im, jm, km)
                    nut = nut-1.0d0

                    write(myrank,'(E16.9)') nut
                enddo
                enddo
                enddo

            endif
        close(myrank)

        deallocate(Mu_h)

    end subroutine cuda_post_instant_3d_nut_fileout
    
    subroutine cuda_post_instant_3d_region_fileout(U,V,W,P,T,Q,C,H,timestep)
        use mpi_subdomain, only : x1, x2, x3, dx1, dx2, dx3, dmx1, dmx2, dmx3
        use mpi_topology , only : myrank, comm_1d_x1, comm_1d_x2, comm_1d_x3
        use mpi
        implicit none
        real(rp),         dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub         ) :: U,V,W,P,T,Q
        real(rp), target, dimension( 0:n1sub  ,  0:n2sub  ,  0:n3sub  , 1:Nps) :: C
        integer ,         dimension(-1:n1sub+1, -1:n2sub+1, -1:n3sub+1       ) :: H
        real(rp), pointer, dimension(:,:,:) :: C_ptr
        integer  :: timestep, Hg
        real(rp) :: ug,vg,wg,tg,pg,qg,cg
        character(len=22) :: filename_instantfield3D

        integer :: stride_i, stride_j, stride_k

        integer :: onebyone, ierr
        integer :: i,j,k,im,jm,km, n1s, n1e, n2s, n2e, n3s, n3e, numpoints1, numpoints2, numpoints3

        filename_instantfield3D='Output_instantfield_3D_region'

        n1s=int(resolution_x*real(10.0,rp))-5 ; n2s=int(resolution_y*real(2.0,rp))+1 ; n3s=int(resolution_z*real(8.5,rp))-5
        n1e=int(resolution_x*real(11.0,rp))+6 ; n2e=int(resolution_y*real(2.0,rp))+1 ; n3e=int(resolution_z*real(9.5,rp))+6
        
        n3s = n3s - n3msub * (comm_1d_x3%myrank)
        n3e = n3e - n3msub * (comm_1d_x3%myrank)

        if((n3s.le.n3msub).and.(n3e.ge.1)) then
            

            if(n3s.lt.1) n3s=1;
            if(n3e.gt.n3msub) n3e=n3msub;

            numpoints1 = n1e-n1s+1; numpoints2 = n2e-n2s+1; numpoints3 = n3e-n3s+1

            open(unit=myrank,file=trim(dir_instantfield)//filename_instantfield3D//xyzrank//'.plt', position='append')
            
            write(myrank,*) 'VARIABLES="X","Y","Z","H","U","W","P","DX","DY",DZ","DMX",DMY",DMZ"'  !--
            write(myrank,*) 'zone t="',timestep,'"','i=',numpoints1,'j=',numpoints2,'k=',numpoints3
            write(myrank,*) 'STRANDID=', timestep
            write(myrank,*) 'SOLUTIONTIME=', time

            do k=n3s,n3e
            do j=n2s,n2e
            do i=n1s,n1e

                Hg = H(i,j,k)
                Ug = U(i,j,k)
                Wg = W(i,j,k)
                Pg = P(i,j,k)

                write(myrank,'(3(E23.16,1x),I2,1x,9(E23.16,1x))') x1(i),x2(j),x3(k), Hg, Ug, Wg, Pg, dx1(i), dx2(j), dx3(k), dmx1(i), dmx2(j), dmx3(k)
            enddo
            enddo
            enddo

            close(myrank)
        endif

    end subroutine cuda_post_instant_3d_region_fileout
end module cuda_post_instant