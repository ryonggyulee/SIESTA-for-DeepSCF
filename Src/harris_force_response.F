      module m_harris_force_response
      use precision, only: dp, grid_p, i8b
      implicit none
      private
      public :: harris_mesh_response, add_feature_force

      type harris_mesh_response
        private
        real(grid_p), allocatable :: delta_rho(:), hartree(:), xc(:)
      contains
        procedure :: build_density_response
        procedure, nopass :: export_xc_grids
        procedure :: set_core_potential
        procedure :: set_valence_fields
      end type harris_mesh_response
      contains

      subroutine build_density_response(this,cell,ntm,ntml,nmpl,
     &          rho_in,norb,maxnd,numd,listdptr,listd,Dscf,
     &          nuo,nuotot,iaorb,iphorb,isa)
      use mesh, only: nsm,nsp
      use m_rhoofd, only: rhoofd
      use moreMeshSubs, only: distMeshData,QUADRATIC,UNIFORM,
     &                        TO_SEQUENTIAL
      use m_iorho, only: write_rho
      class(harris_mesh_response), intent(inout) :: this
      integer, intent(in) :: ntm(3),ntml(3),nmpl,norb,maxnd,nuo,nuotot
      integer, intent(in) :: numd(nuo),listdptr(nuo),listd(*)
      integer, intent(in) :: iaorb(*),iphorb(*),isa(*)
      real(dp), intent(in) :: cell(3,3),Dscf(:,:)
      real(grid_p), intent(in) :: rho_in(:)
      real(grid_p), allocatable :: rho_cluster(:)
      real(dp) :: energy,stress(3,3)
      integer :: ntpl
      external poison

      ntpl = size(rho_in)
      allocate(this%delta_rho(ntpl),this%hartree(ntpl))
      allocate(rho_cluster(nsp*nmpl))
      call rhoofd(norb,nmpl,maxnd,numd,listdptr,listd,1,Dscf,
     &            rho_cluster,nuo,nuotot,iaorb,iphorb,isa)
      call distMeshData(QUADRATIC,rho_cluster,UNIFORM,
     &                  this%delta_rho,TO_SEQUENTIAL)
      deallocate(rho_cluster)

      call write_rho('ForceBS.in.RHO',cell,ntm,nsm,ntpl,1,rho_in)
      call write_rho('ForceBS.out.RHO',cell,ntm,nsm,ntpl,1,
     &               this%delta_rho)
      this%delta_rho = this%delta_rho - rho_in
      call poison(cell,ntml(1),ntml(2),ntml(3),ntm,this%delta_rho,
     &            energy,this%hartree,stress,nsm)
      call write_rho('ForceBS.hartree',cell,ntm,nsm,ntpl,1,
     &               this%hartree)
      end subroutine build_density_response

      subroutine export_xc_grids(cell,ntm,rho_xc,vxc)
      use mesh, only: nsm
      use m_iorho, only: write_rho
      real(dp), intent(in) :: cell(3,3)
      integer, intent(in) :: ntm(3)
      real(grid_p), intent(in) :: rho_xc(:),vxc(:)

      call write_rho('ForceBS.xc.RHO',cell,ntm,nsm,size(rho_xc),1,
     &               rho_xc)
      call write_rho('ForceBS.vxc',cell,ntm,nsm,size(vxc),1,vxc)
      end subroutine export_xc_grids

      subroutine set_core_potential(this,cell,ntm,vscf)
      use mesh, only: nsm
      use m_iorho, only: read_rho
      use sys, only: die
      class(harris_mesh_response), intent(inout) :: this
      real(dp), intent(in) :: cell(3,3)
      integer, intent(in) :: ntm(3)
      real(grid_p), intent(inout) :: vscf(:)
      integer :: kernel_mesh(3)
      real(dp) :: kernel_cell(3,3)

      call prepare_harris_response()
      allocate(this%xc(size(vscf)))
      kernel_mesh = ntm
      call read_rho('ForceBS.xckernel',kernel_cell,kernel_mesh,nsm,
     &              size(vscf),1,this%xc)
      if (any(kernel_mesh /= ntm) .or.
     &    maxval(abs(kernel_cell-cell)) > 1.e-8_dp)
     &   call die('Harris-Foulkes.Force: XC response grid mismatch')
      vscf = vscf + this%xc
      end subroutine set_core_potential

      subroutine set_valence_fields(this,vscf,vaux,drho)
      class(harris_mesh_response), intent(inout) :: this
      real(grid_p), intent(inout) :: vscf(:),vaux(:),drho(:)

C     Only the partial-core force needs the XC kernel. The orbital
C     gradient uses the original potential of the diagonalization.
      vscf = vscf - this%xc
      vaux = vaux + this%hartree
      drho = drho + this%delta_rho
      deallocate(this%xc,this%hartree,this%delta_rho)
      end subroutine set_valence_fields

      subroutine prepare_harris_response()
      use sys, only: die
      integer :: length, status, exit_status
      character(len=:), allocatable :: command
      logical :: kernel, adjoint

      call get_environment_variable('SIESTA_HARRIS_RESPONSE',
     &                              length=length)
      if (length > 0) then
         allocate(character(len=length) :: command)
         call get_environment_variable('SIESTA_HARRIS_RESPONSE',command)
         call execute_command_line(command,cmdstat=status,
     &                             exitstat=exit_status)
         if (status /= 0) call die('Cannot start Harris response')
         if (exit_status /= 0) call die('Harris response failed')
      endif
      inquire(file='ForceBS.xckernel',exist=kernel)
      inquire(file='ForceBS.feature_vjp',exist=adjoint)
      if (.not.(kernel.and.adjoint))
     &   call die('Harris-Foulkes.Force needs ForceBS.xckernel and '//
     &            'ForceBS.feature_vjp for this density and geometry')
      end subroutine prepare_harris_response

      subroutine add_feature_force(na,nua,norb,isa,iaorb,iphorb,indxua,
     &                      datm,force,nml,nmpl,ntpl)
C     Contract the mesh adjoints with the atomic derivatives.
C     Input order: atomic density, ionic charge, overlap, kinetic.
      use mesh, only: dxa,idop,indexp,ipa,mop,nsp,nsm,xdop,xdsp
      use meshphi, only: endpht,lstpht,listp2,phi,DirectPhi
      use atmfuncs, only: psch,rcut,phiatm
      use atm_types, only: species
      use atomlist, only: indxuo
      use moreMeshSubs, only: TO_CLUSTER
      use parallel, only: nodes
      use sys, only: die
      integer, intent(in) :: na,nua,norb,isa(na),iaorb(*),
     &                       iphorb(*),indxua(na)
      real(dp), intent(in) :: datm(norb)
      integer, intent(in) :: nml(3), nmpl, ntpl
      real(dp), intent(inout) :: force(3,nua)
      integer(i8b) :: nbytes
      integer :: ip,isp,kn,io,ia,iu,ic,iop,ip0,isu,col,iunit
      real(dp) :: d(3),rr,x,grad(3),dh(3,3),occ,stored_phi
      real(dp) :: qat(na),qgrad(3,na),qsum,atom_grad(3,na)
      real(dp), allocatable :: input_adj(:),terms(:,:,:)
      real(grid_p), allocatable :: sequential(:),adj(:,:)
      external reord

      if (nodes.ne.1) call die('ForceBS features require one rank')
      allocate(adj(ntpl,4),input_adj(ntpl),sequential(ntpl),
     &         terms(3,nua,4))
      open(newunit=iunit,file='ForceBS.feature_vjp',access='stream',
     &     form='unformatted',status='old',action='read')
      inquire(unit=iunit,size=nbytes)
      if (nbytes /= 4_i8b*ntpl*storage_size(0._dp)/8)
     &   call die('Harris-Foulkes.Force: feature adjoint size mismatch')
      do col=1,4
        read(iunit) input_adj
        sequential(:)=input_adj
        call reord(adj(:,col),sequential,nml,nsm,TO_CLUSTER)
      enddo
      close(iunit)
      deallocate(input_adj,sequential)

      terms=0._dp
      do ip=1,nmpl
        do isp=1,nsp
          ip0=isp+nsp*(ip-1)
          qat=0._dp
          qgrad=0._dp
          atom_grad=0._dp
          do kn=endpht(ip-1)+1,endpht(ip)
            io=lstpht(kn)
            ia=iaorb(io)
            iu=indxuo(io)
            isu=isa(ia)
            ic=iphorb(io)
            occ=datm(iu)
            if (occ.eq.0._dp) cycle
            iop=listp2(kn)
            d=xdsp(:,isp)+xdop(:,iop)-dxa(:,ia)
            if (sum(d*d).ge.rcut(isu,ic)**2) cycle
            call phiatm(isu,ic,d,x,grad)
            call orbital_hessian(isu,ic,d,dh)
            stored_phi=x
            if (.not.DirectPhi) stored_phi=phi(isp,kn)
            atom_grad(:,ia)=atom_grad(:,ia)
     &                     +2._dp*occ*stored_phi*grad
            qat(ia)=qat(ia)+occ*x*x
            qgrad(:,ia)=qgrad(:,ia)+2._dp*occ*x*grad
            terms(:,indxua(ia),4)=terms(:,indxua(ia),4)
     &            +adj(ip0,4)*2._dp*occ*matmul(dh,grad)
          enddo
C         rhoov counts each distinct pair of atoms once.
          qsum=sum(qat)
          do ia=1,na
            iu=indxua(ia)
            terms(:,iu,1)=terms(:,iu,1)+adj(ip0,1)*atom_grad(:,ia)
            terms(:,iu,3)=terms(:,iu,3)
     &                 +adj(ip0,3)*(qsum-qat(ia))*qgrad(:,ia)
          enddo
        enddo
      enddo
      do ia=1,na
        if (ipa(ia).eq.0) cycle
        iu=indxua(ia)
        isu=isa(ia)
        rr=species(isu)%chlocal%cutoff
        do iop=1,mop
          ip=indexp(ipa(ia)+idop(iop))
          if (ip.le.0) cycle
          do isp=1,nsp
            d=xdop(:,iop)+xdsp(:,isp)-dxa(:,ia)
            if (sum(d*d).ge.rr*rr) cycle
            ip0=isp+nsp*(ip-1)
            call psch(isu,d,x,grad)
            terms(:,iu,2)=terms(:,iu,2)+adj(ip0,2)*grad
          enddo
        enddo
      enddo

C     The spatial gradient is minus the atomic derivative.
C     The archived overlap feature is four times the unordered-pair
C     sum used by rhoov here. Its adjoint is in that archived convention.
      force = force + terms(:,:,1) + terms(:,:,2)
     &              + 4._dp*terms(:,:,3) + terms(:,:,4)
      end subroutine add_feature_force

      subroutine orbital_hessian(is,io,d,hess)
C     phiatm multiplies the radial spline by a solid harmonic.
      use atm_types, only: species
      use radial, only: rad_func,rad_get
      use spher_harm, only: rlylm
      use sys, only: die
      integer, intent(in) :: is,io
      real(dp), intent(in) :: d(3)
      real(dp), intent(out) :: hess(3,3)
      type(rad_func), pointer :: f
      real(dp) :: r,y,yp,ypp,t,q(3),ylm(9),gylm(3,9),hy(3,3),c
      integer :: l,m,k,ilm,i,j

      hess=0._dp
      f=>species(is)%orbnl(species(is)%orb_index(io))
      l=species(is)%orb_l(io)
      m=species(is)%orb_m(io)
      if (l.gt.2) call die('ForceBS orbital requires l <= 2')
      r=sqrt(sum(d*d))+1.e-20_dp
      if (r.gt.f%cutoff-1.e-12_dp) return
      if (f%n.lt.2) call die('ForceBS invalid radial spline')
      ilm=l*l+l+m+1
      call rlylm(l,d,ylm,gylm)
      hy=0._dp
      if (l.eq.2) then
        c=sqrt(5._dp/(4._dp*acos(-1._dp)))
        select case(m)
        case (-2)
          hy(1,2)=sqrt(3._dp)*c
          hy(2,1)=hy(1,2)
        case (-1)
          hy(2,3)=-sqrt(3._dp)*c
          hy(3,2)=hy(2,3)
        case (0)
          hy(1,1)=-c
          hy(2,2)=-c
          hy(3,3)=2._dp*c
        case (1)
          hy(1,3)=-sqrt(3._dp)*c
          hy(3,1)=hy(1,3)
        case (2)
          hy(1,1)=sqrt(3._dp)*c
          hy(2,2)=-hy(1,1)
        end select
      endif
C     The radial spline has zero slope at the origin. Use the
C     analytic Hessian limit when a mesh point lies on the atom.
      if (r.lt.1.e-10_dp) then
        hess=f%f(1)*hy
        if (l.eq.0) then
          do i=1,3
            hess(i,i)=ylm(ilm)*f%d2(1)
          enddo
        endif
        return
      endif

      call rad_get(f,r,y,yp)
      k=min(f%n-1,max(1,1+floor(r/f%delta)))
      t=r/f%delta-(k-1)
      ypp=(1._dp-t)*f%d2(k)+t*f%d2(k+1)
      q=d/r
      do i=1,3
        do j=1,3
          hess(i,j)=ylm(ilm)*(ypp-yp/r)*q(i)*q(j)
     &           +yp*(q(i)*gylm(j,ilm)+q(j)*gylm(i,ilm))
     &           +y*hy(i,j)
          if (i.eq.j) hess(i,j)=hess(i,j)+ylm(ilm)*yp/r
        enddo
      enddo
      end subroutine orbital_hessian

      end module m_harris_force_response
