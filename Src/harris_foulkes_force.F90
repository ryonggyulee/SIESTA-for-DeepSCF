! Fixed-input band-sum force and coordinate response of the supplied density.
subroutine write_harris_foulkes_force()
  use precision, only: dp
  use atomlist, only: no_s, no_u, no_l, lasto, lastkb, rmaxo, rmaxv, &
                      iaorb, iphorb, iphkb, indxua, datm
  use siesta_geom, only: na_u, na_s, scell, xa, isa
  use sparse_matrices, only: maxnh, numh, listhptr, listh, Dscf, Escf
  use m_ntm, only: ntm
  use m_spin, only: spin
  use files, only: filesOut_t
  use m_naefs, only: naefs
  use m_dnaefs, only: dnaefs
  use m_kinefsm, only: kinefsm
  use m_nlefsm, only: nlefsm
  use m_overfsm, only: overfsm
  use m_dhscf, only: dhscf, nml, nmpl, ntpl
  use m_harris_force_response, only: add_feature_force, harris_mesh_response
  use iofa_m, only: iofa
  implicit none

  type(filesOut_t) :: files_out
  type(harris_mesh_response) :: response
  real(dp) :: force(3,na_u), stress(3,3), mesh_stress(3,3), dipole(3)
  real(dp) :: energy, enaatm, enascf, uatm, uscf, duscf, duext, exc, dxc
  real(dp), allocatable :: h_work(:,:)

  ! Evaluate on DM_out and its energy-weighted DM without changing the
  ! ordinary force, energy decomposition, or Hamiltonian used by bands.
  allocate(h_work(maxnh,spin%H))
  h_work = 0._dp
  force = 0._dp
  stress = 0._dp
  mesh_stress = 0._dp
  call naefs(na_u,na_s,scell,xa,indxua,rmaxv,isa,energy,force,stress,.true.)
  call dnaefs(na_u,na_s,scell,xa,indxua,rmaxv,isa,energy,force,stress,.true.)
  call kinefsm(na_u,na_s,no_s,scell,xa,indxua,rmaxo,maxnh,maxnh,lasto,iphorb,isa, &
               numh,listhptr,listh,numh,listhptr,listh,spin%spinor,Dscf,energy, &
               force,stress,h_work,matrix_elements_only=.false.)
  call nlefsm(scell,na_u,na_s,isa,xa,indxua,maxnh,maxnh,lasto,lastkb, &
              iphorb,iphkb,numh,listhptr,listh,numh,listhptr,listh,spin%spinor, &
              Dscf,energy,force,stress,h_work,matrix_elements_only=.false.)
  call dhscf(spin%Grid,no_s,iaorb,iphorb,no_l,no_u,na_u,na_s,isa,xa,indxua, &
             ntm,1,0,0,files_out,maxnh,numh,listhptr,listh,Dscf,datm,maxnh, &
             h_work,enaatm,enascf,uatm,uscf,duscf,duext,exc,dxc,dipole,stress, &
             force,mesh_stress,harris_response=response)
  call overfsm(na_u,na_s,no_l,no_s,scell,xa,indxua,rmaxo,lasto,iphorb,isa, &
               maxnh,numh,listhptr,listh,spin,Escf,force,stress)
  call add_feature_force(na_s,na_u,no_s,isa,iaorb,iphorb,indxua,datm,force,nml,nmpl,ntpl)
  call iofa(na_u,force,'FA_harris')
end subroutine write_harris_foulkes_force
