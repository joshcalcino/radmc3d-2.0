module sources_module
  !$ use omp_lib
  use rtglobal_module
  use amrray_module
  use dust_module
  use lines_module
  use gascontinuum_module
  use stars_module
  use ioput_module
  use userdef_module
  use mathroutines_module
  use montecarlo_module
  use constants_module
  !
  ! Basic variables
  !
  integer :: sources_nrfreq,sources_align_munr
  logical :: sources_secondorder,sources_catch_doppler_line
  logical :: sources_interpol_jnu=.true.
  logical :: sources_localobserver=.false.  
  double precision :: sources_observer_position(1:3)
  !
  ! Some basic arrays
  !
  double precision, allocatable :: sources_frequencies(:)
  double precision, allocatable :: sources_freq_c1(:),sources_freq_c2(:)
  double precision, allocatable :: sources_dustdens(:),sources_dusttemp(:)
  double precision, allocatable :: sources_dustkappa_a(:,:),sources_dustkappa_s(:,:)
  double precision, allocatable :: sources_dustkappa_tot(:,:)
  double precision, allocatable :: sources_alpha_a(:),sources_alpha_s(:)
  !
  ! Arrays for the aligned grains mode
  !
  double precision, allocatable :: sources_align_mu(:)
  double precision, allocatable :: sources_align_orth(:,:,:),sources_align_para(:,:,:)
  !
  !    Arrays for templates of stellar source spectra
  !
  double precision, allocatable :: sources_stellarsrc_templates(:,:)
  !
  !    Arrays for the second order integration with corner vertices
  !
  !    NOTE: snu either means S_nu (source function) or j_nu (emissivity)
  !          depending on the setting of sources_interpol_jnu.
  !
  double precision, allocatable :: sources_vertex_snu(:,:)
  double precision, allocatable :: sources_vertex_anu(:)
  double precision, allocatable :: sources_cell_snu(:,:)
  double precision, allocatable :: sources_cell_anu(:)
  !
  !    Arrays for doppler catching algorithm
  !
  double precision, allocatable :: sources_vertex_doppler(:)
  double precision, allocatable :: sources_vertex_turb(:)
  double precision, allocatable :: sources_vertex_temp(:)
  double precision, allocatable :: sources_vertex_line_nup(:,:)
  double precision, allocatable :: sources_vertex_line_ndown(:,:)
  double precision, allocatable :: sources_cell_doppler(:)
!  double precision, allocatable :: sources_cell_turb(:)
!  double precision, allocatable :: sources_cell_temp(:)
  double precision, allocatable :: sources_cell_line_nup(:,:)
  double precision, allocatable :: sources_cell_line_ndown(:,:)
  integer :: sources_vertex_lines_nractivetot=0
  !
  double precision :: sources_local_doppler_curr,sources_local_turb_curr,sources_local_temp_curr
  double precision, allocatable :: sources_local_line_nup_curr(:)
  double precision, allocatable :: sources_local_line_ndown_curr(:)
  !
  double precision :: sources_local_doppler_prev,sources_local_turb_prev,sources_local_temp_prev
  double precision, allocatable :: sources_local_line_nup_prev(:)
  double precision, allocatable :: sources_local_line_ndown_prev(:)
  !
  double precision :: sources_local_doppler_end,sources_local_turb_end,sources_local_temp_end
  double precision, allocatable :: sources_local_line_nup_end(:)
  double precision, allocatable :: sources_local_line_ndown_end(:)

  !$OMP THREADPRIVATE(sources_dustdens,sources_dusttemp)
  !!!!!!$OMP THREADPRIVATE(sources_dustkappa_a,sources_dustkappa_s)
  !$OMP THREADPRIVATE(sources_alpha_a,sources_alpha_s)
  !$OMP THREADPRIVATE(sources_local_doppler_curr,sources_local_turb_curr,sources_local_temp_curr)
  !$OMP THREADPRIVATE(sources_local_line_nup_curr,sources_local_line_ndown_curr)
  !$OMP THREADPRIVATE(sources_local_doppler_prev,sources_local_turb_prev,sources_local_temp_prev)
  !$OMP THREADPRIVATE(sources_local_line_nup_prev,sources_local_line_ndown_prev)
  !$OMP THREADPRIVATE(sources_local_doppler_end,sources_local_turb_end,sources_local_temp_end)
  !$OMP THREADPRIVATE(sources_local_line_nup_end,sources_local_line_ndown_end)
contains

!-------------------------------------------------------------------
!                   INITIALIZE THE SOURCES MODULE
!-------------------------------------------------------------------
subroutine sources_init(nrfreq,frequencies,secondorder,doppcatch)
  implicit none
  integer :: nrfreq
  logical :: secondorder,doppcatch,havealignopac
  integer :: ierr,inu,ispec,itempl,iinu,imu
  double precision :: temp,eps,orth,para
  double precision :: frequencies(nrfreq)
  !
  ! Memorize nr of frequencies and order
  !
  sources_nrfreq             = nrfreq
  sources_secondorder        = secondorder
  sources_catch_doppler_line = doppcatch
  !
  ! Allocate the sources_frequencies array
  !
  if(allocated(sources_frequencies)) deallocate(sources_frequencies)
  allocate(sources_frequencies(1:sources_nrfreq),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR in sources module: Could not allocate sources_frequencies() array'
     stop
  endif
  sources_frequencies(1:nrfreq) = frequencies(1:nrfreq)
  if(allocated(sources_freq_c1)) deallocate(sources_freq_c1)
  if(allocated(sources_freq_c2)) deallocate(sources_freq_c2)
  allocate(sources_freq_c1(1:sources_nrfreq),sources_freq_c2(1:sources_nrfreq),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR in sources module: Could not allocate sources_freq_c1/c2 arrays'
     stop
  endif
  do inu=1,sources_nrfreq
     sources_freq_c1(inu) = 4.7989d-11 * sources_frequencies(inu)
     sources_freq_c2(inu) = 1.47455d-47 * sources_frequencies(inu) * &
                            sources_frequencies(inu) * sources_frequencies(inu)
  enddo
  !
  ! Allocate the arrays for the dust 
  !
  if(rt_incl_dust) then
     !$OMP PARALLEL
     allocate(sources_dustdens(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustdens() array'
        stop
     endif
     !$OMP END PARALLEL
     !$OMP PARALLEL
     allocate(sources_dusttemp(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dusttemp() array'
        stop
     endif
     !$OMP END PARALLEL
     allocate(sources_dustkappa_a(1:nrfreq,1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustkappa_a()'
        stop 
     endif
     allocate(sources_dustkappa_s(1:nrfreq,1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustkappa_s()'
        stop 
     endif
     allocate(sources_dustkappa_tot(1:nrfreq,1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustkappa_tot()'
        stop
     endif
     !$OMP PARALLEL
     allocate(sources_alpha_a(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_alpha_a()'
        stop 
     endif
     !$OMP END PARALLEL
     !$OMP PARALLEL
     allocate(sources_alpha_s(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_alpha_s()'
        stop 
     endif
     !$OMP END PARALLEL
     !
     ! Get the dust opacities 
     !
     temp    = 100.d0     ! Arbitrary temperature...
     do inu=1,nrfreq
        do ispec=1,dust_nr_species
           sources_dustkappa_a(inu,ispec) =    &
                find_dust_kappa_interpol(sources_frequencies(inu),ispec,temp,1,0,0)
           sources_dustkappa_s(inu,ispec) =    &
                find_dust_kappa_interpol(sources_frequencies(inu),ispec,temp,0,1,0)
        enddo
     enddo
     !
     ! If scattering_mode is 0, then put kappa_s to zero
     ! 
     if(scattering_mode.eq.0) then
        do ispec=1,dust_nr_species
           do inu=1,sources_nrfreq
              sources_dustkappa_s(inu,ispec) = 0.d0
           enddo
        enddo
     endif
     do ispec=1,dust_nr_species
        do inu=1,sources_nrfreq
           sources_dustkappa_tot(inu,ispec) = sources_dustkappa_a(inu,ispec) + sources_dustkappa_s(inu,ispec)
        enddo
     enddo
     !
     ! Grain alignment mode
     !
     if(alignment_mode.ne.0) then
        !
        ! Do a few checks for grain alignment mode
        !
        if(rt_incl_lines) then
           write(stdo,*) 'ERROR: If alignment_mode is switched on, then gas lines are incompatible...'
           stop
        endif
        if(.not.allocated(grainalign_dir)) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then the alignment vector ', &
                'field must be read. Appears to be a bug in the code.'
           stop
        endif
        if(align_munr.eq.0) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then align_munr ', &
                'must be larger than 0. Appears to be a bug in the code.'
           stop
        endif
        if(.not.allocated(align_mui_grid)) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then a global align_mui_grid ', &
                'must be present. Appears to be a bug in the code.'
           stop
        endif
        havealignopac = .false.
        do ispec=1,dust_nr_species
           if(associated(dust_kappa_arrays(ispec)%alignmu)) then
              havealignopac = .true.
           endif
        enddo
        if(.not.havealignopac) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then at least one of the ', &
                'dust opacities must be accompanied by a file dustkapalignfact_*.inp ', &
                'which sets the strength and shape of the alignment effect.'
           stop
        endif
        !
        ! Allocate the global alignfact arrays
        !
        sources_align_munr = align_munr
        if(allocated(sources_align_mu)) deallocate(sources_align_mu)
        if(allocated(sources_align_orth)) deallocate(sources_align_orth)
        if(allocated(sources_align_para)) deallocate(sources_align_para)
        allocate(sources_align_mu(sources_align_munr))
        allocate(sources_align_orth(sources_align_munr,sources_nrfreq,dust_nr_species))
        allocate(sources_align_para(sources_align_munr,sources_nrfreq,dust_nr_species))
        !
        ! Now fill these arrays
        !
        sources_align_mu(:) = align_mui_grid(:)
        do ispec=1,dust_nr_species
           do inu=1,nrfreq
              do imu=1,sources_align_munr
                 call find_dust_alignfact_interpol(sources_frequencies(inu), &
                      sources_align_mu(imu),ispec,1,0,.true.,orth,para)
                 sources_align_orth(imu,inu,ispec) = orth
                 sources_align_para(imu,inu,ispec) = para
              enddo
           enddo
        enddo
     endif
  endif
  !
  ! If we wish to do second order integration of the formal transfer equation,
  ! then we must set up the vertex grid (corner-based grid), or at least
  ! check that it is set up.
  !
  if(sources_secondorder) then
     !
     ! Set up the corner vertex grid
     !
     if(.not.allocated(amr_vertex_cells)) then
        write(stdo,*) 'Setting up the vertices (cell corners) for second order transfer...'
        call amr_set_up_vertices()
        !#########################
        !#########################
        ! MAYBE THERE IS A BUG HERE: WE MUST MAKE A SPECIAL TREATMENT OF THE MIDPLANE IF MIRROR SYMMETRY IS PRESENT.
        ! THIS CAN ONLY EASILY BE FIXED INSIDE AMR_SET_UP_VERTICES VIA AN OPTIONAL ARGUMENT
        ! HOWEVER, THIS IS ONLY A MINOR PROBLEM, SINCE SRC/ALP REMAINS CORRECT; ONLY THE OPACITY OF THE CELL IS SMALLER
        !#########################
        !#########################
     endif
     !
     ! Allocate the j_nu and alpha_nu arrays at the vertices. Note that
     ! it would take presumably too much memory to store the entire
     ! jnu(inu,ivert) array. So we store just one frequency at a time.
     ! This means also that this works only in the one-wavelength-at-
     ! a-time raytracing mode.
     !
     if(.not.allocated(sources_vertex_snu))                    &
          allocate(sources_vertex_snu(1:amr_nr_vertices_max,1:4))
     if(.not.allocated(sources_vertex_anu))                    &
          allocate(sources_vertex_anu(1:amr_nr_vertices_max))
     if(.not.allocated(sources_cell_snu))                      &
          allocate(sources_cell_snu(1:amr_nr_vertices_max,1:4))
     if(.not.allocated(sources_cell_anu))                      &
          allocate(sources_cell_anu(1:amr_nr_vertices_max))
     !
     ! If we want to do doppler-catching of lines, then we must allocate
     ! further arrays
     !
     if(sources_catch_doppler_line) then
        if(.not.allocated(sources_vertex_doppler))                    &
             allocate(sources_vertex_doppler(1:amr_nr_vertices_max))
        if(.not.allocated(sources_cell_doppler))                    &
             allocate(sources_cell_doppler(1:amr_nrleafs_max))
        if(.not.allocated(sources_vertex_turb))                    &
             allocate(sources_vertex_turb(1:amr_nr_vertices_max))
!        if(.not.allocated(sources_cell_turb))                    &
!             allocate(sources_cell_turb(1:amr_nrleafs_max))
        if(.not.allocated(sources_vertex_temp))                    &
             allocate(sources_vertex_temp(1:amr_nr_vertices_max))
!        if(.not.allocated(sources_cell_temp))                    &
!             allocate(sources_cell_temp(1:amr_nrleafs_max))
     endif
     !
  endif
  !
  ! Allocate arrays for the stellar source templates, and
  ! map the templates onto these frequencies
  !
  if(stellarsrc_nrtemplates.gt.0) then
     allocate(sources_stellarsrc_templates(1:sources_nrfreq,1:stellarsrc_nrtemplates),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate stellarsrc templates.'
        stop
     endif
     do itempl=1,stellarsrc_nrtemplates
        do inu=1,sources_nrfreq
           call hunt(freq_nu,freq_nr,sources_frequencies(inu),iinu)
           if((iinu.lt.1).or.(iinu.ge.freq_nr)) then
              sources_stellarsrc_templates(inu,itempl) = 0.d0
           else
              eps = ( sources_frequencies(inu) - freq_nu(iinu) ) / &
                    ( freq_nu(iinu+1) - freq_nu(iinu) )
              if((eps.lt.0.d0).or.(eps.gt.1.d0)) stop 674
              sources_stellarsrc_templates(inu,itempl) = &
                   (1.d0-eps)*stellarsrc_templates(iinu,itempl) + &
                          eps*stellarsrc_templates(iinu+1,itempl)
           endif
        enddo
     enddo
  endif
end subroutine sources_init

!-------------------------------------------------------------------
!                     PARTIAL CLEANUP SOURCES
!-------------------------------------------------------------------
subroutine sources_partial_cleanup()
  implicit none
  !$OMP PARALLEL
  if(allocated(sources_dustdens)) deallocate(sources_dustdens)
  if(allocated(sources_dusttemp)) deallocate(sources_dusttemp)
  !$OMP END PARALLEL
  if(allocated(sources_dustkappa_a)) deallocate(sources_dustkappa_a)
  if(allocated(sources_dustkappa_s)) deallocate(sources_dustkappa_s)
  if(allocated(sources_dustkappa_tot)) deallocate(sources_dustkappa_tot)
  !$OMP PARALLEL
  if(allocated(sources_alpha_a)) deallocate(sources_alpha_a)
  if(allocated(sources_alpha_s)) deallocate(sources_alpha_s)
  !$OMP END PARALLEL
  if(allocated(sources_align_mu)) deallocate(sources_align_mu)
  if(allocated(sources_align_orth)) deallocate(sources_align_orth)
  if(allocated(sources_align_para)) deallocate(sources_align_para)
  if(allocated(sources_stellarsrc_templates)) deallocate(sources_stellarsrc_templates)
end subroutine sources_partial_cleanup

!-------------------------------------------------------------------
!                         CLEANUP SOURCES
!-------------------------------------------------------------------
subroutine sources_cleanup()
  implicit none
  !
  ! Call the partial cleanup
  !
  call sources_partial_cleanup()
  !
  ! Deallocate the frequency array
  !
  if(allocated(sources_frequencies)) deallocate(sources_frequencies)
  if(allocated(sources_freq_c1)) deallocate(sources_freq_c1)
  if(allocated(sources_freq_c2)) deallocate(sources_freq_c2)
  sources_nrfreq = 0
  !
  ! ...Any vertex grid arrays for the sources module
  !
  if(allocated(sources_vertex_snu)) deallocate(sources_vertex_snu)
  if(allocated(sources_vertex_anu)) deallocate(sources_vertex_anu)
  if(allocated(sources_cell_snu)) deallocate(sources_cell_snu)
  if(allocated(sources_cell_anu)) deallocate(sources_cell_anu)
  !
  ! ...Any doppler catching stuff
  !
  if(allocated(sources_vertex_doppler)) deallocate(sources_vertex_doppler)
  if(allocated(sources_cell_doppler)) deallocate(sources_cell_doppler)
  if(allocated(sources_vertex_turb)) deallocate(sources_vertex_turb)
!  if(allocated(sources_cell_turb)) deallocate(sources_cell_turb)
  if(allocated(sources_vertex_temp)) deallocate(sources_vertex_temp)
!  if(allocated(sources_cell_temp)) deallocate(sources_cell_temp)
  if(allocated(sources_vertex_line_nup)) deallocate(sources_vertex_line_nup)
  if(allocated(sources_vertex_line_ndown)) deallocate(sources_vertex_line_ndown)
  if(allocated(sources_cell_line_nup)) deallocate(sources_cell_line_nup)
  if(allocated(sources_cell_line_ndown)) deallocate(sources_cell_line_ndown)
  !$OMP PARALLEL
  if(allocated(sources_local_line_nup_curr)) deallocate(sources_local_line_nup_curr)
  if(allocated(sources_local_line_ndown_curr)) deallocate(sources_local_line_ndown_curr)
  if(allocated(sources_local_line_nup_prev)) deallocate(sources_local_line_nup_prev)
  if(allocated(sources_local_line_ndown_prev)) deallocate(sources_local_line_ndown_prev)
  if(allocated(sources_local_line_nup_end)) deallocate(sources_local_line_nup_end)
  if(allocated(sources_local_line_ndown_end)) deallocate(sources_local_line_ndown_end)
  !$OMP END PARALLEL
  !
  ! Stellar source templates
  !
  if(allocated(sources_stellarsrc_templates)) deallocate(sources_stellarsrc_templates)
end subroutine sources_cleanup

!-------------------------------------------------------------------
!           COMPUTE AND STORE POPULATIONS IN GLOBAL ARRAY
!-------------------------------------------------------------------
subroutine lines_compute_and_store_local_populations(action)
  implicit none
  integer :: action,index,ierr,ilevsub,ilevel,ispec
  integer, allocatable :: ilevmax_15(:)
  type(amr_branch), pointer :: a
  double precision, allocatable :: pop(:,:)
  double precision :: velgrad,xav,yav,zav,turb
  integer :: ixx,iyy,izz,idum
  character*80 :: sispec,slevel
  !
  ! Action=0 means do nothing, action=1 means compute if not yet computed,
  ! action=2 means re-compute.
  !
  if(action.eq.0) then
     return
  elseif(action.eq.1) then
     if(allocated(lines_levelpop)) return
  endif
  !
  ! Check
  !
  if(lines_nrlevels_subset_max.le.0) then
!     write(stdo,*) 'ERROR: lines_nrlevels_subset_max is zero...'
!     write(stdo,*) '       Cannot allocate level population array...'
!     stop
     return
  endif
  !
  ! Allocate local population array
  !
  allocate(pop(1:lines_maxnrlevels,1:lines_nr_species),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: Could not allocate local pop() array'
     stop
  endif
  allocate(ilevmax_15(1:lines_nr_species),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: Could not allocate local ilevmax_15() array'
     stop
  endif
  !
  ! Remove any already existing array
  !
  if(allocated(lines_levelpop)) deallocate(lines_levelpop)
  !
  ! Create the level populations array
  !
  allocate(lines_levelpop(1:lines_nrlevels_subset_max,1:lines_nr_species,1:nrcells),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: Could not allocate the lines_levelpop() array'
     stop
  endif
  !
  ! Message
  !
  write(stdo,*) 'Computing level populations, and storing them in global array...'
  call flush(stdo)
  !
  ! Checks
  !
  if(lines_mode.eq.1) then 
     if(.not.allocated(lines_partition_temperature)) then
        write(stdo,*) 'ERROR: wanting to compute level populations '
        write(stdo,*) '       according to LTE prescription, but'
        write(stdo,*) '       partition function array not allocated.'
        stop 
     endif
  endif
  if(.not.allocated(gastemp)) then
     write(stdo,*) 'ERROR: Wanting to compute level populations '
     write(stdo,*) '       according to LTE prescription, but'
     write(stdo,*) '       gastemp array not allocated.'
     stop
  endif
  if(.not.allocated(gas_chemspec_numberdens)) then
     write(stdo,*) 'ERROR: Wanting to compute level populations '
     write(stdo,*) '       according to LTE prescription, but'
     write(stdo,*) '       gas_chemspec_numberdens array not allocated.'
     stop
  endif
  if(lines_mode.ge.3) then
     if(.not.allocated(collpartner_numberdens)) then
        write(stdo,*) 'ERROR: Wanting to compute non-LTE level populations but'
        write(stdo,*) '       collpartner_numberdens(:,:) array not allocated.'
        stop
     endif
  endif
  !
  ! For being able to report later how many iterations for LVG or
  ! escape probability on average are used, reset a counter
  !
  lines_lvgesc_nriter   = 0.d0
  lines_lvgesc_nrsolves = 0.d0
  !
  ! Reset the maser warning flag
  !
  lines_maser_warning = .false.
  !
  ! For being able to check if we waste CPU time on always-empty
  ! levels, we reset the ilevmax_15
  !
  ilevmax_15(:) = 1
  !
  ! Now do the big loop over all cells
  !
  call amr_resetcount()
  call amr_nextcell(index)
  do while(index.ge.0)
     if(index.gt.0) then
        !
        ! Compute the local level populations
        !
        if(lines_mode.eq.1) then
           !
           ! LTE populations
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 call lines_compute_ltepop(ispec,             &
                      lines_nrlevels(ispec),gastemp(index),   &
                      gas_chemspec_numberdens(ispec,index),   &
                      pop(:,ispec))
              endif
           enddo
        elseif(lines_mode.eq.2) then
           !
           ! User-defined populations
           !
           ! Find the mid-cell position
           !
           if(amr_tree_present) then
              !
              ! If the AMR tree is available, then use that 
              !
              a => amr_index_to_leaf(index)%link
              xav = amr_finegrid_xc(a%ixyzf(1),1,a%level)
              yav = amr_finegrid_xc(a%ixyzf(2),2,a%level)
              zav = amr_finegrid_xc(a%ixyzf(3),3,a%level)
           else
              !
              ! For a regular grid, use ixx,iyy,izz
              !
              call amr_regular_get_vertex_ixyz(index,ixx,iyy,izz)
              xav = amr_finegrid_xc(ixx,1,0)
              yav = amr_finegrid_xc(iyy,2,0)
              zav = amr_finegrid_xc(izz,3,0)
           endif
           !
           ! User-defined population calculation
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 call userdef_compute_levelpop(ispec,            &
                      lines_nrlevels(ispec),index,               &
                      xav,yav,zav,                               &
                      gas_chemspec_numberdens(ispec,index),      &
                      pop(:,ispec))
              endif
           enddo
        elseif(lines_mode.eq.3) then
           !
           ! LVG (Sobolev) populations
           !
           ! First determine the velocity gradient
           !
           call lines_compute_velgradient(index,velgrad)
           !
           ! Now compute, with this velocity gradient, the
           ! LVG populations.
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 if(lines_collisions_npartners(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no collision rates are loaded for'
                    write(stdo,*) '        this molecule, ispec=',ispec
                    stop
                 endif
                 if(lines_collisions_npartners_used(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no number densities of collision partners have been'
                    write(stdo,*) '        specified for this molecule, ispec=',ispec
                    stop
                 endif
                 !
                 ! Decide whether or not to include Escape Probability in
                 ! the LVG computation (i.e. a max length scale to assure
                 ! that for low velocity gradient the optical depth does
                 ! not go to infinity).
                 !
                 if(allocated(lines_escprob_lengthscale)) then
                    if(allocated(lines_microturb)) then
                       turb = lines_microturb(index)
                    else
                       turb = 0.d0
                    endif
                    call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                      lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                      lines_collisions_npartmax,gastemp(index),                    &
                      gas_chemspec_numberdens(ispec,index),                        &
                      collpartner_numberdens(:,index),velgrad,                     &
                      pop(:,ispec),lengthscale=lines_escprob_lengthscale(index),   &
                      turb=turb)
                 else
                    call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                      lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                      lines_collisions_npartmax,gastemp(index),                    &
                      gas_chemspec_numberdens(ispec,index),                        &
                      collpartner_numberdens(:,index),velgrad,                     &
                      pop(:,ispec))
                 endif
              endif
           enddo
        elseif(lines_mode.eq.4) then
           !
           ! Optically thin non-LTE populations
           !
           ! Now compute the populations
           ! 
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 if(lines_collisions_npartners(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no collision rates are loaded for'
                    write(stdo,*) '        this molecule, ispec=',ispec
                    stop
                 endif
                 if(lines_collisions_npartners_used(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no number densities of collision partners have been'
                    write(stdo,*) '        specified for this molecule, ispec=',ispec
                    stop
                 endif
                 call lines_compute_optthinpop(ispec,lines_nrlevels(ispec),        &
                      lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                      lines_collisions_npartmax,gastemp(index),                    &
                      gas_chemspec_numberdens(ispec,index),                        &
                      collpartner_numberdens(:,index),                             &
                      pop(:,ispec))
              endif
           enddo
        else
           write(stdo,*) 'ERROR: line_mode not known'
           stop
        endif
        !
        ! Now store these populations, but only those of the level
        ! subset. This is meant to save memory. By default, however, the
        ! subset is the full set.
        !
        do ispec=1,lines_nr_species
           if(lines_species_fullmolec(ispec)) then
              do ilevsub=1,lines_nrlevels_subset(ispec)
                 ilevel = lines_levels_subset(ilevsub,ispec)
                 lines_levelpop(ilevsub,ispec,index) = pop(ilevel,ispec)
              enddo
           endif
        enddo
        !
        ! Find the max ilevel that is relatively populated more than 1d-15
        !
        do ispec=1,lines_nr_species
           if(lines_species_fullmolec(ispec)) then
              ilevel = lines_nrlevels(ispec)
              do ilevel=lines_nrlevels(ispec),1,-1
                 if(pop(ilevel,ispec).gt.1d-15*gas_chemspec_numberdens(ispec,index)) exit
              enddo
              if(ilevel.gt.ilevmax_15(ispec)) then
                 ilevmax_15(ispec) = ilevel
              endif
           endif
        enddo
        !
     endif
     call amr_nextcell(index)
  enddo
  !
  ! Message about the nr of iterations
  !
  if(lines_lvgesc_nrsolves.gt.0.d0) then
     lines_lvgesc_nriter = lines_lvgesc_nriter / lines_lvgesc_nrsolves
     write(stdo,*) '---> Average nr of iterations in the LVG/escape-probability solver: ',lines_lvgesc_nriter
  endif
  !
  ! If masers are detected, then make a message
  !
  if(lines_maser_warning) then
     write(stdo,*) 'WARNING: Masering (negative opacity) was detected in the line transfer.'
     write(stdo,*) '         In those cases the opacity was set to 0 in the non-LTE iteration.'
  endif
  !
  ! Message about nr of levels that are non-zero populated
  ! (only for non-LTE stuff, because only then is it useful
  ! to know, because only then one can save substantial
  ! amount of computing time by trimming the molecular
  ! input files
  !
  if(lines_mode.gt.1) then
     do ispec=1,lines_nr_species
        if(lines_species_fullmolec(ispec)) then
           if(ilevmax_15(ispec).lt.lines_nrlevels(ispec)) then
              call integer_to_string(ispec,sispec)
              idum = ilevmax_15(ispec)
              call integer_to_string(idum,slevel)
              write(stdo,*) '---> For molecule/atom '//trim(sispec)//' only levels up to ilevel='//trim(slevel)// &
                   ' are populated above 1E-15 (fractional population).' 
              idum = lines_nrlevels(ispec)-ilevmax_15(ispec)
              call integer_to_string(idum,slevel)
              write(stdo,*) '     This means that the top '//trim(slevel)//' levels are as good as empty everywhere.'
              write(stdo,*) '     This is not a problem, but if the code is slow, maybe it is because'
              write(stdo,*) '     it wastes time doing matrix LU-decomposition for more levels than necessary.'
              write(stdo,*) '     By trimming these top levels from the molecular/atomic data file you could'
              write(stdo,*) '     speed up the code. But beware: if you later have a hotter setup and still'
              write(stdo,*) '     use the trimmed molecular data file, you might get wrong results. So this'
              write(stdo,*) '     speed-up advice is at your own risk!'
           endif
        endif
     enddo
  endif
  !
  ! Deallocate
  !
  deallocate(pop)
  deallocate(ilevmax_15)
  !
end subroutine lines_compute_and_store_local_populations

!-------------------------------------------------------------------------
!                      GET SRC AND ALP LOCALLY 
!-------------------------------------------------------------------------
subroutine sources_get_src_alp(inu0,inu1,nf,src,alp,inclstokes)
  implicit none
  integer :: ispec,inu,itemplate,inu0,inu1,nf,ilevel,ilevsub,ridx
  double precision :: dum,dummy,src(nf,1:4),alp(nf)
  double precision :: xav,yav,zav
  double precision :: rlen,cosp,sinp,cost,sint,vx,vy,vz,inv_rcyl,inv_rlen
  double precision :: velgrad,turb
  double precision :: levent,phievent
  double precision :: rho_s,temp_s,t_cached,inv_t,c1_min,c1_max,c1_mid,c1_span
  double precision :: x_mid,dx_max,e_mid,em1_mid,dx,expm1_dx,xx,inv_alp
  double precision :: bnu_loc(inu0:inu1)
  integer :: iphievent
  logical :: inclstokes,bnu_nonzero
  ridx = ray_index
  !
  ! Find the local dust densities
  !
  if(rt_incl_dust) then
     if(ridx.ge.1) then
        sources_dustdens(:) = dustdens(:,ridx)
        sources_dusttemp(:) = dusttemp(:,ridx)
     else
        sources_dustdens(:) = 0.d0
        sources_dusttemp(:) = 1.d0
     endif
  endif
  !
  ! Find the local line-related quantities
  !
  if(rt_incl_lines) then
     if(ray_index.ge.1) then
        if(debug_check_all.eq.1) then
           if(.not.allocated(lines_ray_levpop)) stop 3023
           if(.not.allocated(gas_chemspec_numberdens)) stop 3024
           if((lines_mode.gt.0).and..not.allocated(lines_levelpop)) stop 3025
        endif
        !
        ! Compute the local level populations
        !
        if(lines_mode.gt.0) then
           !
           ! Get the level populations from the big stored array,
           ! meaning that the (should) have been calculated 
           ! beforehand.
           !
           ! NOTE: Only the levels from the subset that is stored
           !       are copied. The populations other levels remain
           !       undefined. 
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then           
                 if(debug_check_all.ne.0) then
                    lines_ray_levpop(:,ispec,1) = 1d90
                 endif
                 do ilevsub=1,lines_nrlevels_subset(ispec)
                    ilevel = lines_levels_subset(ilevsub,ispec)
                    lines_ray_levpop(ilevel,ispec,1) =            &
                         lines_levelpop(ilevsub,ispec,ridx)
                 enddo
              endif
           enddo
           !
        elseif(lines_mode.eq.-1) then
           !
           ! On-the-fly LTE population calculation
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 call lines_compute_ltepop_subset(lines_nrlevels(ispec),    &
                      active_nrlevels(ispec),                               &
                      active_levels(:,ispec),                               &
                      ispec,gastemp(ray_index),                             &
                      gas_chemspec_numberdens(ispec,ray_index),             &
                      lines_ray_levpop(:,ispec,1))
              endif
           enddo
        elseif(lines_mode.eq.-2) then
           !
           ! On-the-fly user-defined populations
           ! 
           ! First find the "average" position along this ray segment
           !
           xav = 0.5d0 * ( ray_cart_x + ray_prev_x )
           yav = 0.5d0 * ( ray_cart_y + ray_prev_y )
           zav = 0.5d0 * ( ray_cart_z + ray_prev_z )
           !
           ! On-the-fly user-defined population calculation
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 call userdef_compute_levelpop(ispec,                &
                      lines_nrlevels(ispec),ray_index,               &
                      xav,yav,zav,                                   &
                      gas_chemspec_numberdens(ispec,ray_index),      &
                      lines_ray_levpop(:,ispec,1))
              endif
           enddo
        elseif(lines_mode.eq.-3) then
           !
           ! On-the-fly LVG (Sobolev) populations
           !
           ! First determine the velocity gradient
           !
           call lines_compute_velgradient(ray_index,velgrad)
           !
           ! Now compute, with this velocity gradient, the
           ! LVG populations.
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 if(lines_collisions_npartners(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no collision rates are loaded for'
                    write(stdo,*) '        this molecule, ispec=',ispec
                    stop
                 endif
                 if(lines_collisions_npartners_used(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no number densities of collision partners have been'
                    write(stdo,*) '        specified for this molecule, ispec=',ispec
                    stop
                 endif
                 !
                 ! Decide whether or not to include Escape Probability in
                 ! the LVG computation (i.e. a max length scale to assure
                 ! that for low velocity gradient the optical depth does
                 ! not go to infinity).
                 !
                 if(allocated(lines_escprob_lengthscale)) then
                    if(allocated(lines_microturb)) then
                       turb = lines_microturb(ray_index)
                    else
                       turb = 0.d0
                    endif
                    call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                      lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                      lines_collisions_npartmax,gastemp(ray_index),                &
                      gas_chemspec_numberdens(ispec,ray_index),                    &
                      collpartner_numberdens(:,ray_index),                         &
                      velgrad,lines_ray_levpop(:,ispec,1),                         &
                      lengthscale=lines_escprob_lengthscale(ray_index),            &
                      turb=turb)
                 else
                    call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                      lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                      lines_collisions_npartmax,gastemp(ray_index),                &
                      gas_chemspec_numberdens(ispec,ray_index),                    &
                      collpartner_numberdens(:,ray_index),                         &
                      velgrad,lines_ray_levpop(:,ispec,1))
                 endif
              endif
           enddo
        elseif(lines_mode.eq.-4) then
           !
           ! On-the-fly optically thin non-LTE populations
           !
           ! Now compute the populations
           ! 
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 if(lines_collisions_npartners(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no collision rates are loaded for'
                    write(stdo,*) '        this molecule, ispec=',ispec
                    stop
                 endif
                 if(lines_collisions_npartners_used(ispec).eq.0) then
                    write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                    write(stdo,*) '        no number densities of collision partners have been'
                    write(stdo,*) '        specified for this molecule, ispec=',ispec
                    stop
                 endif
                 call lines_compute_optthinpop(ispec,lines_nrlevels(ispec),        &
                      lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                      lines_collisions_npartmax,gastemp(ray_index),                &
                      gas_chemspec_numberdens(ispec,ray_index),                    &
                      collpartner_numberdens(:,ray_index),                         &
                      lines_ray_levpop(:,ispec,1))
              endif
           enddo
        elseif(lines_mode.eq.-10) then
           !
           ! Entirely general userdef routine for computation of level populations
           ! NOTE: This mode is only available as on-the-fly calculation.
           !
           call userdef_general_compute_levelpop(ray_index, lines_ray_levpop(:,:,1))
        else
           write(stdo,*) 'ERROR: line_mode not known'
           stop
        endif
        !
        ! Copy the temperature and turbulence to local variable
        !
        lines_ray_temp(1)       = gastemp(ray_index)
        if(allocated(lines_microturb)) then
           lines_ray_turb(1)    = lines_microturb(ray_index)
        else
           lines_ray_turb(1)    = 1.d-30
        endif
        !
        ! If linelist molecules are present, then we must also store the
        ! number densities of the molecules
        !
        if(allocated(lines_linelist_eup)) then
           do ispec=1,lines_nr_species
              lines_ray_nrdens(ispec,1) = gas_chemspec_numberdens(ispec,ray_index)
           enddo
        endif
        !
        ! Compute the Lorentz delta parameter in case we are using the Voigt profile
        ! (Added by Thomas Peters 2011)
        !
        if(lines_profile.eq.1) call userdef_compute_lorentz_delta(ray_index)
        !
        ! Compute the doppler shift
        !
        ! ********** CHECK THE SIGN! ***********
        !
        if(igrid_coord.lt.100) then
           !
           ! Cartesian coordinates:
           !
           dummy = gasvelocity(1,ray_index) * ray_cart_dirx +   &
                   gasvelocity(2,ray_index) * ray_cart_diry +   &
                   gasvelocity(3,ray_index) * ray_cart_dirz
        elseif(igrid_coord.lt.200) then
           !
           ! Spherical coordinates: Here component 1 is the v_r component,
           ! component 2 is the v_theta component (in the same unit as
           ! v_r, i.e. cm/s) and component 3 is the v_phi component (also
           ! in the same unit: cm/s).
           !
           xav      = 0.5d0 * ( ray_cart_x + ray_prev_x )
           yav      = 0.5d0 * ( ray_cart_y + ray_prev_y )
           zav      = 0.5d0 * ( ray_cart_z + ray_prev_z )
           dummy    = xav*xav + yav*yav
           rlen     = sqrt(dummy + zav*zav) + 1d-90
           dummy    = sqrt(dummy) + 1d-90
           inv_rcyl = 1.d0 / dummy
           inv_rlen = 1.d0 / rlen
           cosp     = xav * inv_rcyl
           sinp     = yav * inv_rcyl
           cost     = zav * inv_rlen
           sint     = dummy * inv_rlen
           dummy    = sint * gasvelocity(1,ridx) + cost * gasvelocity(2,ridx)
           vx       = cosp * dummy - sinp * gasvelocity(3,ridx)
           vy       = sinp * dummy + cosp * gasvelocity(3,ridx)
           vz       = cost * gasvelocity(1,ridx) - sint * gasvelocity(2,ridx)
           dummy    = vx * ray_cart_dirx + vy * ray_cart_diry + vz * ray_cart_dirz
        else
           stop 501
        endif
        lines_ray_doppler(1) = dummy / cc
        !
     else
        !
        ! Not in the grid, so put everything to zero
        !
        lines_ray_levpop(:,:,1) = 0.d0
        lines_ray_temp(1)       = 1d-2
        lines_ray_turb(1)       = 1d-30
        lines_ray_doppler(1)    = 1d-30
     endif
  endif
  !
  ! Compute the source terms and extinction coefficients
  !
  ! ...Reset the alp and src
  !
  alp(inu0:inu1) = 0.d0
  if(inclstokes) then
     src(inu0:inu1,1:4) = 0.d0
  else
     src(inu0:inu1,1) = 0.d0
  endif
  !
  ! Now only add sources if ray_index.gt.0
  !
  if(ridx.gt.0) then
     !
     ! ...Add the dust emission and extinction (species outer, unit-stride in inu;
     !    reuses B_nu across identical temperatures and uses exact 1-exp Horner
     !    expansion across narrow spectral line cubes).
     !
     if(rt_incl_dust) then
        if(alignment_mode.eq.0) then
           c1_min = sources_freq_c1(inu0)
           c1_max = c1_min
           do inu=inu0+1,inu1
              if(sources_freq_c1(inu).lt.c1_min) c1_min = sources_freq_c1(inu)
              if(sources_freq_c1(inu).gt.c1_max) c1_max = sources_freq_c1(inu)
           enddo
           c1_mid   = 0.5d0 * (c1_min + c1_max)
           c1_span  = 0.5d0 * (c1_max - c1_min)
           t_cached = -1.d0
           bnu_nonzero = .false.
           do ispec=1,dust_nr_species
              rho_s = dustdens(ispec,ridx)
              if(rho_s.eq.0.d0) cycle
              do inu=inu0,inu1
                 alp(inu) = alp(inu) + rho_s * sources_dustkappa_tot(inu,ispec)
              enddo
              temp_s = dusttemp(ispec,ridx)
              if(temp_s.gt.0.d0) then
                 if(temp_s.ne.t_cached) then
                    t_cached = temp_s
                    inv_t    = 1.d0 / temp_s
                    x_mid    = c1_mid * inv_t
                    dx_max   = c1_span * inv_t
                    if((x_mid - dx_max).gt.709.78271d0) then
                       bnu_nonzero = .false.
                    else
                       bnu_nonzero = .true.
                       if((dx_max.le.1.d-2).and.((x_mid + dx_max).lt.709.7d0)) then
                          e_mid   = exp(x_mid)
                          em1_mid = e_mid - 1.d0
                          do inu=inu0,inu1
                             dx = (sources_freq_c1(inu) - c1_mid) * inv_t
                             expm1_dx = dx * (1.d0 + dx*(0.5d0 + dx*((1.d0/6.d0) + &
                                        dx*((1.d0/24.d0) + dx*((1.d0/120.d0) + dx*(1.d0/720.d0))))))
                             bnu_loc(inu) = sources_freq_c2(inu) / (em1_mid + e_mid * expm1_dx) + 1.d-290
                          enddo
                       else
                          do inu=inu0,inu1
                             xx = sources_freq_c1(inu) * inv_t
                             if(xx.gt.709.78271d0) then
                                bnu_loc(inu) = 0.d0
                             else
                                bnu_loc(inu) = sources_freq_c2(inu) / (exp(xx) - 1.d0) + 1.d-290
                             endif
                          enddo
                       endif
                    endif
                 endif
                 if(bnu_nonzero) then
                    do inu=inu0,inu1
                       src(inu,1) = src(inu,1) + (rho_s * sources_dustkappa_a(inu,ispec)) * bnu_loc(inu)
                    enddo
                 endif
              endif
           enddo
        else
           do ispec=1,dust_nr_species
              rho_s = dustdens(ispec,ridx)
              if(rho_s.eq.0.d0) cycle
              do inu=inu0,inu1
                 alp(inu) = alp(inu) + rho_s * sources_dustkappa_s(inu,ispec)
              enddo
           enddo
        endif
        !
        ! Then the scattering part; hoist 2D azimuthal index outside frequency loop
        !
        if(scattering_mode.ge.1) then
           if(.not.dust_2daniso) then
              if(inclstokes) then
                 if(camera_mcscat_monochromatic) then
                    do inu=inu0,inu1
                       src(inu,1:4) = src(inu,1:4) + mcscat_scatsrc_iquv(1:4,mcscat_current_dir,1,ridx)
                    enddo
                 else
                    do inu=inu0,inu1
                       src(inu,1:4) = src(inu,1:4) + mcscat_scatsrc_iquv(1:4,mcscat_current_dir,inu,ridx)
                    enddo
                 endif
              else
                 if(camera_mcscat_monochromatic) then
                    do inu=inu0,inu1
                       src(inu,1) = src(inu,1) + mcscat_scatsrc_iquv(1,mcscat_current_dir,1,ridx)
                    enddo
                 else
                    do inu=inu0,inu1
                       src(inu,1) = src(inu,1) + mcscat_scatsrc_iquv(1,mcscat_current_dir,inu,ridx)
                    enddo
                 endif
              endif
           else
              xav = 0.5d0 * ( ray_cart_x + ray_prev_x )
              yav = 0.5d0 * ( ray_cart_y + ray_prev_y )
              zav = 0.5d0 * ( ray_cart_z + ray_prev_z )
              levent = sqrt(xav*xav + yav*yav)
              if(abs(xav).gt.1d-8*levent) then
                 phievent = atan(yav/xav)
                 if(phievent.lt.0.d0) phievent = phievent + pi
                 if(yav.lt.0.d0) phievent = phievent + pi
              else
                 if(yav.gt.0.d0) then
                    phievent = pihalf
                 else
                    phievent = pi + pihalf
                 endif
              endif
              iphievent = floor(dust_2daniso_nphi*phievent/twopi) + 1
              if(iphievent.eq.dust_2daniso_nphi+1) iphievent = dust_2daniso_nphi
              if(inclstokes) then
                 if(camera_mcscat_monochromatic) then
                    do inu=inu0,inu1
                       src(inu,1:4) = src(inu,1:4) + 0.5d0 * (mcscat_scatsrc_iquv(1:4,iphievent,1,ridx) + &
                                                              mcscat_scatsrc_iquv(1:4,iphievent+1,1,ridx))
                    enddo
                 else
                    do inu=inu0,inu1
                       src(inu,1:4) = src(inu,1:4) + 0.5d0 * (mcscat_scatsrc_iquv(1:4,iphievent,inu,ridx) + &
                                                              mcscat_scatsrc_iquv(1:4,iphievent+1,inu,ridx))
                    enddo
                 endif
              else
                 if(camera_mcscat_monochromatic) then
                    do inu=inu0,inu1
                       src(inu,1) = src(inu,1) + 0.5d0 * (mcscat_scatsrc_iquv(1,iphievent,1,ridx) + &
                                                          mcscat_scatsrc_iquv(1,iphievent+1,1,ridx))
                    enddo
                 else
                    do inu=inu0,inu1
                       src(inu,1) = src(inu,1) + 0.5d0 * (mcscat_scatsrc_iquv(1,iphievent,inu,ridx) + &
                                                          mcscat_scatsrc_iquv(1,iphievent+1,inu,ridx))
                    enddo
                 endif
              endif
           endif
        endif
     endif
     !
     ! ...Then the continuous stellar source part
     !    Note: the fourpi factor is not needed here, because the stellarsrc_templates
     !          are already in "per steradian" form.
     !
     if(incl_stellarsrc.ne.0) then
        do inu=inu0,inu1
           dum = 0.d0
           do itemplate=1,stellarsrc_nrtemplates
              stellarsrc_cum(itemplate) = dum
              dum = dum + stellarsrc_dens(itemplate,ray_index) *      &
                          sources_stellarsrc_templates(inu,itemplate)
           enddo
           src(inu,1) = src(inu,1) + dum 
        enddo
     endif
     !
     ! ...Then the PAH part 
     !
     !########## STILL TO DO ###########
     ! 
     ! ...Add gas continuum sources, if applicable
     !
     if(rt_incl_gascont) then
        call gascont_addto_jnu_alpnu(ray_index,sources_nrfreq,inu0,inu1,   &
             sources_frequencies(:),src(:,1),alp(:))
     endif
     !
     ! ...Add the line sources and extinction, unless we use
     !    the doppler catching algorith in which case we must
     !    do the final adding of the line emission and extinction
     !    on-the-fly during the ray-tracing (and thus possibly
     !    during the sub-cell steps along the ray).
     !
     if(rt_incl_lines.and.(.not.sources_catch_doppler_line)) then
        call lines_serial_addto_jnu_alpnu(sources_nrfreq,inu0,inu1,   &
             sources_frequencies(:),src(:,1),alp(:))
     endif
     !
     ! ...Add the user-defined emissivity and absorptivity
     !
     if(rt_incl_userdef_srcalp) then
        call userdef_srcalp(ray_index,sources_nrfreq,inu0,inu1,     &
                            sources_frequencies(:),src(:,:),alp(:))
     endif
     !
     ! Now divide by the total opacity to obtain the source function
     !
     if(inclstokes) then
        do inu=inu0,inu1
           inv_alp    = 1.d0 / (alp(inu) + 1d-199)
           src(inu,1) = src(inu,1) * inv_alp
           src(inu,2) = src(inu,2) * inv_alp
           src(inu,3) = src(inu,3) * inv_alp
           src(inu,4) = src(inu,4) * inv_alp
        enddo
     else
        do inu=inu0,inu1
           src(inu,1) = src(inu,1) / (alp(inu) + 1d-199)
        enddo
     endif
  endif
  !
end subroutine sources_get_src_alp


!==========================================================================
!        SUBROUTINES FOR SECOND ORDER INTEGRATION ON VERTEX GRID
!==========================================================================

!--------------------------------------------------------------------------
!            COMPUTE SOURCE FUNCTION AND ALPHA AT VERTICES
!
! This subroutine is used for the second-order integration of the transfer
! equation. For this we need to know the sources at the corner points.
!
! NOTE: If sources_interpol_jnu is set, then snu = jnu rather than the
!       source function jnu/anu. 
!
! NOTE: Before calling this subroutine, please set the ray_cart_dirx,y,z
!       to the correct values: the direction in which the rays toward the
!       observer point. If you use local observer mode, then you must
!       let the sources_module know by setting sources_localobserver=.true.
!       and setting sources_observer_position(:) to the position of the
!       observer.
!--------------------------------------------------------------------------
subroutine sources_compute_snualphanu_at_vertices(inu,inclstokes)
  implicit none
  integer :: inu,nact
  double precision :: dirx,diry,dirz
  logical :: inclstokes,can_parallel_cells
  !
  ! Check if frequency index is in range
  !
  if(inu.gt.sources_nrfreq) then
     write(stdo,*) 'ERROR when computing snu and alphanu at vertices:'
     write(stdo,*) '      inu out of range.'
     stop
  endif
  if(sources_localobserver) then
     write(stdo,*) 'Local observer for now not possible in second order integration'
     stop
  endif
  !
  ! Capture observer direction from thread 0 before entering parallel region
  ! because ray_cart_dirx/y/z are THREADPRIVATE.
  !
  dirx = ray_cart_dirx
  diry = ray_cart_diry
  dirz = ray_cart_dirz
  nact = sources_vertex_lines_nractivetot
  !
  ! On-the-fly LVG/optthin/userdef line modes (lines_mode <= -2), Voigt userdef
  ! profiles, and userdef_srcalp can touch shared module state; all standard
  ! continuum, precomputed-population, and on-the-fly LTE modes are thread-safe.
  !
  can_parallel_cells = (.not.rt_incl_userdef_srcalp) .and. &
       ((.not.rt_incl_lines) .or. ((lines_mode.ge.-1).and.(lines_profile.eq.0)))
  !
  ! Fill the cell center values of j_nu and alpha_nu
  !
  !$OMP PARALLEL IF(can_parallel_cells)
  call sources_vertex_fill_cells()
  !$OMP END PARALLEL
  !
  ! Now average these onto the corner vertices (always thread-safe and
  ! bit-for-bit identical to serial because each vertex writes a disjoint index).
  !
  !$OMP PARALLEL
  call sources_vertex_fill_corners()
  !$OMP END PARALLEL
  !
contains
  subroutine sources_vertex_fill_cells()
    implicit none
    integer :: icell,ridx,ixx,iyy,izz,icnt
    double precision :: r,theta,phi
    double precision, allocatable :: src(:,:),alp(:)
    double precision, allocatable :: nup(:),ndown(:)
    type(amr_branch), pointer :: b
    !
    allocate(src(1:sources_nrfreq,1:4))
    allocate(alp(1:sources_nrfreq))
    if(sources_catch_doppler_line) then
       allocate(nup(1:nact))
       allocate(ndown(1:nact))
    endif
    !
    ray_cart_dirx = dirx
    ray_cart_diry = diry
    ray_cart_dirz = dirz
    !
    !$OMP DO SCHEDULE(guided)
    do icell=1,nrcells
       !
       ! Find the position of the cell
       !
       if(amr_tree_present) then
          ridx      = cellindex(icell)
          ray_index = ridx
          b => amr_index_to_leaf(ridx)%link
          if(.not.associated(b)) stop 3130
          ray_cart_x = amr_finegrid_xc(b%ixyzf(1),1,b%level)
          ray_cart_y = amr_finegrid_xc(b%ixyzf(2),2,b%level)
          ray_cart_z = amr_finegrid_xc(b%ixyzf(3),3,b%level)
       else
          ridx      = icell
          ray_index = ridx
          call amr_regular_get_ixyz(ridx,ixx,iyy,izz)
          ray_cart_x = amr_finegrid_xc(ixx,1,0)
          ray_cart_y = amr_finegrid_xc(iyy,2,0)
          ray_cart_z = amr_finegrid_xc(izz,3,0)
       endif
       !
       ! If spherical coordinates, then convert to cartesian
       ! BUGFIX: 06.03.2015-2
       !
       if((igrid_coord.ge.100).and.(igrid_coord.lt.200)) then
          r          = ray_cart_x
          theta      = ray_cart_y
          phi        = ray_cart_z
          ray_cart_x = r*sin(theta)*cos(phi)
          ray_cart_y = r*sin(theta)*sin(phi)
          ray_cart_z = r*cos(theta)
       endif
       !
       ! Copy also to prev
       !
       ray_prev_x = ray_cart_x
       ray_prev_y = ray_cart_y
       ray_prev_z = ray_cart_z
       !
       ! Compute the j_nu and alpha_nu, as well as (if requested)
       ! the line level populations and other line-related stuff.
       !
       call sources_get_src_alp(inu,inu,sources_nrfreq,src,alp,inclstokes)
       !
       ! Fill the anu and jnu
       !
       sources_cell_anu(ridx) = alp(inu)
       if(inclstokes) then
          if(sources_interpol_jnu) then
             sources_cell_snu(ridx,1:4) = src(inu,1:4)*alp(inu)
          else
             sources_cell_snu(ridx,1:4) = src(inu,1:4)
          endif
       else
          if(sources_interpol_jnu) then
             sources_cell_snu(ridx,1) = src(inu,1)*alp(inu)
          else
             sources_cell_snu(ridx,1) = src(inu,1)
          endif
       endif
       !
       ! If sources_catch_doppler_line option is set, then fill the line stuff
       !
       if(sources_catch_doppler_line) then
          sources_cell_doppler(ridx) = lines_ray_doppler(1)
          call lines_get_active_nup_ndown(nact,nup,ndown)
          do icnt=1,nact
             sources_cell_line_nup(icnt,ridx)   = nup(icnt)
             sources_cell_line_ndown(icnt,ridx) = ndown(icnt)
          enddo
       endif
    enddo
    !$OMP END DO
    !
    deallocate(src,alp)
    if(allocated(nup)) deallocate(nup,ndown)
  end subroutine sources_vertex_fill_cells
  !
  subroutine sources_vertex_fill_corners()
    implicit none
    integer :: ivt,ix,iy,iz,ixx,iyy,izz,jx,jy,jz,idx_cell,cnt,icnt
    double precision :: snu(1:4),anu,dpl,trb,tmp,inv_cnt
    double precision, allocatable :: nup(:),ndown(:)
    !
    if(sources_catch_doppler_line) then
       allocate(nup(1:nact))
       allocate(ndown(1:nact))
    endif
    !
    !$OMP DO SCHEDULE(guided)
    do ivt=1,amr_nr_vertices
       snu(1:4)=0.d0
       anu=0.d0
       cnt=0
       if(sources_catch_doppler_line) then
          dpl        = 0.d0
          trb        = 0.d0
          tmp        = 0.d0
          nup(:)     = 0.d0
          ndown(:)   = 0.d0
       endif
       if(.not.amr_tree_present) then
          call amr_regular_get_vertex_ixyz(ivt,ixx,iyy,izz)
       endif
       do iz=1,1+amr_zdim
          do iy=1,1+amr_ydim
             do ix=1,1+amr_xdim
                !
                ! Find the cell connecting to the vertex in this octant
                !
                if(amr_tree_present) then
                   if(associated(amr_vertex_cells(ix,iy,iz,ivt)%link)) then
                      idx_cell = amr_vertex_cells(ix,iy,iz,ivt)%link%leafindex
                   else
                      idx_cell = 0
                   endif
                else
                   if(amr_xdim.eq.1) then
                      jx = ixx+ix-2
                   else
                      jx = 1
                   endif
                   if(amr_ydim.eq.1) then
                      jy = iyy+iy-2
                   else
                      jy = 1
                   endif
                   if(amr_zdim.eq.1) then
                      jz = izz+iz-2
                   else
                      jz = 1
                   endif
                   !
                   ! Special treatment if phi is cyclic
                   !
                   if(amr_cyclic_xyz(3)) then
                      if(jz.lt.1) jz=amr_grid_nz
                      if(jz.gt.amr_grid_nz) jz=1
                   endif
                   !
                   ! Special treatment of theta if near the midplane
                   !
                   if(jy.gt.amr_grid_ny) then
                      if(amrray_mirror_equator) then
                         jy = amr_grid_ny
                      endif
                   endif
                   !
                   ! For the rest simply check if we are on the grid or not
                   !
                   if((jx.ge.1).and.(jx.le.amr_grid_nx).and. &
                      (jy.ge.1).and.(jy.le.amr_grid_ny).and. &
                      (jz.ge.1).and.(jz.le.amr_grid_nz)) then
                      idx_cell = jx+((jy-1)+(jz-1)*amr_grid_ny)*amr_grid_nx
                   else
                      idx_cell = 0
                   endif
                endif
                if(idx_cell.gt.0) then
                   if(inclstokes) then
                      snu(1:4) = snu(1:4) + sources_cell_snu(idx_cell,1:4)
                   else
                      snu(1) = snu(1) + sources_cell_snu(idx_cell,1)
                   endif
                   anu = anu + sources_cell_anu(idx_cell)
                   if(sources_catch_doppler_line) then
                      dpl = dpl + sources_cell_doppler(idx_cell)
                      if(allocated(lines_microturb)) trb = trb + lines_microturb(idx_cell)
                      tmp = tmp + gastemp(idx_cell)
                      do icnt=1,nact
                         nup(icnt)   = nup(icnt)   + sources_cell_line_nup(icnt,idx_cell)
                         ndown(icnt) = ndown(icnt) + sources_cell_line_ndown(icnt,idx_cell)
                      enddo
                   endif
                   cnt = cnt + 1
                endif
             enddo
          enddo
       enddo
       if(cnt.ge.1) then
          inv_cnt = 1.d0 / cnt
          if(inclstokes) then
             snu(1:4) = snu(1:4) * inv_cnt
          else
             snu(1) = snu(1) * inv_cnt
          endif
          anu = anu * inv_cnt
          if(sources_catch_doppler_line) then
             dpl = dpl * inv_cnt
             trb = trb * inv_cnt
             tmp = tmp * inv_cnt
             do icnt=1,nact
                nup(icnt)   = nup(icnt)   * inv_cnt
                ndown(icnt) = ndown(icnt) * inv_cnt
             enddo
          endif
       endif
       if(inclstokes) then
          sources_vertex_snu(ivt,1:4) = snu(1:4)
       else
          sources_vertex_snu(ivt,1) = snu(1)
       endif
       sources_vertex_anu(ivt) = anu
       if(sources_catch_doppler_line) then
          sources_vertex_doppler(ivt) = dpl
          sources_vertex_turb(ivt)    = trb
          sources_vertex_temp(ivt)    = tmp
          do icnt=1,nact
             sources_vertex_line_nup(icnt,ivt)   = nup(icnt)
             sources_vertex_line_ndown(icnt,ivt) = ndown(icnt)
          enddo
       endif
    enddo
    !$OMP END DO
    !
    if(allocated(nup)) deallocate(nup,ndown)
  end subroutine sources_vertex_fill_corners
end subroutine sources_compute_snualphanu_at_vertices


!-------------------------------------------------------------------------
!             DO LINEAR INTERPOLATION OF ALPHA AND SOURCE
!
! This subroutine does the bilinear interpolation of the s_nu and alpha_nu
! (snu and anu) at the cell interfaces, based on the values at the cell
! corners (vertices).
!
! NOTE: If sources_interpol_jnu is set, then snu = jnu rather than the
!       source function jnu/anu. 
! 
! NOTE: This routine also uses information from the latest call to
!       amrray_find_next_location_***() to determine on which cell 
!       interface we are currently.
!-------------------------------------------------------------------------
subroutine sources_find_srcalp_interpol(x,y,z,snu,anu,inclstokes, &
     ridx_in,ridx_next_in,icross_in,ix_in,iy_in,iz_in,is_cart_spher, &
     dpl_out,trb_out,tmp_out,nact_in,nup_out,ndown_out)
  implicit none
  double precision, intent(in)  :: x,y,z
  double precision, intent(out) :: snu(1:4),anu
  logical, intent(in)           :: inclstokes
  integer, intent(in)           :: ridx_in,ridx_next_in,icross_in
  integer, intent(in)           :: ix_in,iy_in,iz_in
  logical, intent(in)           :: is_cart_spher
  double precision, intent(inout) :: dpl_out,trb_out,tmp_out
  integer, intent(in)           :: nact_in
  double precision, intent(inout) :: nup_out(1:nact_in),ndown_out(1:nact_in)
  integer :: index,icross,ivt00,ivt01,ivt10,ivt11
  integer :: ivt000,ivt001,ivt010,ivt011
  integer :: ivt100,ivt101,ivt110,ivt111
  type(amr_branch), pointer :: a
  double precision :: cx,cy,cz,r2
  double precision :: epsx,epsx1,epsy,epsy1,epsz,epsz1
  double precision :: epsa,epsa1,epsb,epsb1
  double precision :: w00,w10,w01,w11
  double precision :: w000,w010,w001,w011,w100,w110,w101,w111
  double precision :: x0,x1,y0,y1,z0,z1
  integer :: ixx,iyy,izz,nnx,nny,icnt,iy_base,iz_base
  !
  ! Small computation
  !
  nnx = amr_grid_nx + amr_xdim
  nny = amr_grid_ny + amr_ydim
  !
  ! Check which cell to use (zero THREADPRIVATE accesses)
  !
  if(icross_in.gt.0) then
     index  = ridx_in
     icross = icross_in
  elseif(icross_in.lt.0) then
     index  = ridx_next_in
     icross = -icross_in
  else
     if(ridx_in.le.0) then
        snu(1:4) = 0.d0
        anu      = 1d-99
        return
     else
        index  = ridx_in
        icross = 0
     endif
  endif
  !
  ! Check
  !
  if(index.le.0) then
     write(stdo,*) 'ERROR in srcalp interpol: index le 0'
     stop
  endif
  if(amr_tree_present) then
     a => amr_index_to_leaf(index)%link
     if(.not.associated(a)) then
        write(stdo,*) 'ERROR in srcalp interpol: link to leaf not associated'
        stop
     endif
  else
     if(ix_in.gt.0) then
        ixx = ix_in
        iyy = iy_in
        izz = iz_in
     else
        call amr_regular_get_ixyz(index,ixx,iyy,izz)
     endif
  endif
  !
  ! Face-selective coordinate transform for spherical grids:
  ! compute ONLY the coordinates actually needed by the crossed face
  ! (skips acos on theta-walls and skips atan on phi-walls, bit-for-bit identical
  ! to amr_xyz_to_rthphi for the coordinates that are computed).
  !
  if(is_cart_spher) then
     cx = 0.d0; cy = 0.d0; cz = 0.d0
     if((icross.eq.0).or.(icross.ge.3).or.(amr_ydim.eq.1)) then
        r2 = x*x + y*y + z*z
        cx = sqrt(r2)
     endif
     if((amr_ydim.eq.1).and.(icross.ne.3).and.(icross.ne.4)) then
        if(z.eq.0.d0) then
           cy = pihalf
        else
           cy = acos(z/(cx+1d-199))
        endif
     endif
     if((amr_zdim.eq.1).and.(icross.ne.5).and.(icross.ne.6)) then
        if(x.eq.0.d0) then
           if(y.ge.0.d0) then
              cz = pihalf
           else
              cz = 3.d0*pihalf
           endif
        else
           cz = atan(y/x)
           if(x.gt.0.d0) then
              if(y.lt.0.d0) cz = cz + twopi
           else
              cz = cz + pi
           endif
        endif
        if((cz.lt.0.d0).or.(cz.gt.twopi)) stop 1319
     endif
  else
     cx = x; cy = y; cz = z
  endif
  !
  ! Trilinear (icross == 0) vs unified bilinear face interpolation (icross == 1..6)
  !
  if(icross.eq.0) then
     if(amr_tree_present) then
        if(amr_xdim.eq.1) then
           x0 = amr_finegrid_xi(a%ixyzf(1),1,a%level)
           x1 = amr_finegrid_xi(a%ixyzf(1)+1,1,a%level)
           epsx = (cx-x0)/(x1-x0); epsx1 = 1.d0-epsx
           if((epsx.lt.-1d-6).or.(epsx.gt.1.000001d0)) stop 2091
        else
           epsx = 0.d0; epsx1 = 1.d0
        endif
        if(amr_ydim.eq.1) then
           y0 = amr_finegrid_xi(a%ixyzf(2),2,a%level)
           y1 = amr_finegrid_xi(a%ixyzf(2)+1,2,a%level)
           epsy = (cy-y0)/(y1-y0); epsy1 = 1.d0-epsy
           if((epsy.lt.-1d-6).or.(epsy.gt.1.000001d0)) stop 2091
        else
           epsy = 0.d0; epsy1 = 1.d0
        endif
        if(amr_zdim.eq.1) then
           z0 = amr_finegrid_xi(a%ixyzf(3),3,a%level)
           z1 = amr_finegrid_xi(a%ixyzf(3)+1,3,a%level)
           epsz = (cz-z0)/(z1-z0); epsz1 = 1.d0-epsz
           if((epsz.lt.-1d-6).or.(epsz.gt.1.000001d0)) stop 2092
        else
           epsz = 0.d0; epsz1 = 1.d0
        endif
        ivt000 = amr_cell_corners(1,1,1,index)
        ivt010 = amr_cell_corners(1,1+amr_ydim,1,index)
        ivt001 = amr_cell_corners(1,1,1+amr_zdim,index)
        ivt011 = amr_cell_corners(1,1+amr_ydim,1+amr_zdim,index)
        ivt100 = amr_cell_corners(1+amr_xdim,1,1,index)
        ivt110 = amr_cell_corners(1+amr_xdim,1+amr_ydim,1,index)
        ivt101 = amr_cell_corners(1+amr_xdim,1,1+amr_zdim,index)
        ivt111 = amr_cell_corners(1+amr_xdim,1+amr_ydim,1+amr_zdim,index)
     else
        if(amr_xdim.eq.1) then
           x0 = amr_finegrid_xi(ixx,1,0); x1 = amr_finegrid_xi(ixx+1,1,0)
           epsx = (cx-x0)/(x1-x0); epsx1 = 1.d0-epsx
           if((epsx.lt.-1d-6).or.(epsx.gt.1.000001d0)) stop 2091
        else
           epsx = 0.d0; epsx1 = 1.d0
        endif
        if(amr_ydim.eq.1) then
           y0 = amr_finegrid_xi(iyy,2,0); y1 = amr_finegrid_xi(iyy+1,2,0)
           epsy = (cy-y0)/(y1-y0); epsy1 = 1.d0-epsy
           if((epsy.lt.-1d-6).or.(epsy.gt.1.000001d0)) stop 2091
        else
           epsy = 0.d0; epsy1 = 1.d0
        endif
        if(amr_zdim.eq.1) then
           z0 = amr_finegrid_xi(izz,3,0); z1 = amr_finegrid_xi(izz+1,3,0)
           epsz = (cz-z0)/(z1-z0); epsz1 = 1.d0-epsz
           if((epsz.lt.-1d-6).or.(epsz.gt.1.000001d0)) stop 2092
        else
           epsz = 0.d0; epsz1 = 1.d0
        endif
        iy_base = iyy - 1
        iz_base = izz - 1
        ivt000 = ixx+(iy_base+iz_base*nny)*nnx
        ivt010 = ixx+((iy_base+amr_ydim)+iz_base*nny)*nnx
        ivt001 = ixx+(iy_base+(iz_base+amr_zdim)*nny)*nnx
        ivt011 = ixx+((iy_base+amr_ydim)+(iz_base+amr_zdim)*nny)*nnx
        ivt100 = ivt000 + amr_xdim
        ivt110 = ivt010 + amr_xdim
        ivt101 = ivt001 + amr_xdim
        ivt111 = ivt011 + amr_xdim
     endif
     w000 = epsx1*epsz1*epsy1; w010 = epsx1*epsz1*epsy
     w001 = epsx1*epsz*epsy1;  w011 = epsx1*epsz*epsy
     w100 = epsx*epsz1*epsy1;  w110 = epsx*epsz1*epsy
     w101 = epsx*epsz*epsy1;   w111 = epsx*epsz*epsy
     if(inclstokes) then
        snu(1:4) = w000*sources_vertex_snu(ivt000,1:4) + w010*sources_vertex_snu(ivt010,1:4) + &
                   w001*sources_vertex_snu(ivt001,1:4) + w011*sources_vertex_snu(ivt011,1:4) + &
                   w100*sources_vertex_snu(ivt100,1:4) + w110*sources_vertex_snu(ivt110,1:4) + &
                   w101*sources_vertex_snu(ivt101,1:4) + w111*sources_vertex_snu(ivt111,1:4)
     else
        snu(1) = w000*sources_vertex_snu(ivt000,1) + w010*sources_vertex_snu(ivt010,1) + &
                 w001*sources_vertex_snu(ivt001,1) + w011*sources_vertex_snu(ivt011,1) + &
                 w100*sources_vertex_snu(ivt100,1) + w110*sources_vertex_snu(ivt110,1) + &
                 w101*sources_vertex_snu(ivt101,1) + w111*sources_vertex_snu(ivt111,1)
     endif
     anu = w000*sources_vertex_anu(ivt000) + w010*sources_vertex_anu(ivt010) + &
           w001*sources_vertex_anu(ivt001) + w011*sources_vertex_anu(ivt011) + &
           w100*sources_vertex_anu(ivt100) + w110*sources_vertex_anu(ivt110) + &
           w101*sources_vertex_anu(ivt101) + w111*sources_vertex_anu(ivt111)
     if(sources_catch_doppler_line) then
        dpl_out = w000*sources_vertex_doppler(ivt000) + w010*sources_vertex_doppler(ivt010) + &
                  w001*sources_vertex_doppler(ivt001) + w011*sources_vertex_doppler(ivt011) + &
                  w100*sources_vertex_doppler(ivt100) + w110*sources_vertex_doppler(ivt110) + &
                  w101*sources_vertex_doppler(ivt101) + w111*sources_vertex_doppler(ivt111)
        trb_out = w000*sources_vertex_turb(ivt000) + w010*sources_vertex_turb(ivt010) + &
                  w001*sources_vertex_turb(ivt001) + w011*sources_vertex_turb(ivt011) + &
                  w100*sources_vertex_turb(ivt100) + w110*sources_vertex_turb(ivt110) + &
                  w101*sources_vertex_turb(ivt101) + w111*sources_vertex_turb(ivt111)
        tmp_out = w000*sources_vertex_temp(ivt000) + w010*sources_vertex_temp(ivt010) + &
                  w001*sources_vertex_temp(ivt001) + w011*sources_vertex_temp(ivt011) + &
                  w100*sources_vertex_temp(ivt100) + w110*sources_vertex_temp(ivt110) + &
                  w101*sources_vertex_temp(ivt101) + w111*sources_vertex_temp(ivt111)
        do icnt=1,nact_in
           nup_out(icnt) = w000*sources_vertex_line_nup(icnt,ivt000) + w010*sources_vertex_line_nup(icnt,ivt010) + &
                           w001*sources_vertex_line_nup(icnt,ivt001) + w011*sources_vertex_line_nup(icnt,ivt011) + &
                           w100*sources_vertex_line_nup(icnt,ivt100) + w110*sources_vertex_line_nup(icnt,ivt110) + &
                           w101*sources_vertex_line_nup(icnt,ivt101) + w111*sources_vertex_line_nup(icnt,ivt111)
           ndown_out(icnt) = w000*sources_vertex_line_ndown(icnt,ivt000) + w010*sources_vertex_line_ndown(icnt,ivt010) + &
                             w001*sources_vertex_line_ndown(icnt,ivt001) + w011*sources_vertex_line_ndown(icnt,ivt011) + &
                             w100*sources_vertex_line_ndown(icnt,ivt100) + w110*sources_vertex_line_ndown(icnt,ivt110) + &
                             w101*sources_vertex_line_ndown(icnt,ivt101) + w111*sources_vertex_line_ndown(icnt,ivt111)
        enddo
     endif
     return
  endif
  !
  ! Cell face crossing (icross = 1..6): find 4 corner vertices and (epsa, epsb)
  !
  select case(icross)
  case(1,2)
     if(amr_tree_present) then
        if(amr_ydim.eq.1) then
           y0 = amr_finegrid_xi(a%ixyzf(2),2,a%level)
           y1 = amr_finegrid_xi(a%ixyzf(2)+1,2,a%level)
           epsa = (cy-y0)/(y1-y0); epsa1 = 1.d0-epsa
           if((epsa.lt.-1d-6).or.(epsa.gt.1.000001d0)) stop 2091
        else
           epsa = 0.d0; epsa1 = 1.d0
        endif
        if(amr_zdim.eq.1) then
           z0 = amr_finegrid_xi(a%ixyzf(3),3,a%level)
           z1 = amr_finegrid_xi(a%ixyzf(3)+1,3,a%level)
           epsb = (cz-z0)/(z1-z0); epsb1 = 1.d0-epsb
           if((epsb.lt.-1d-6).or.(epsb.gt.1.000001d0)) stop 2092
        else
           epsb = 0.d0; epsb1 = 1.d0
        endif
        ivt00 = amr_cell_corners(icross,1,1,index)
        ivt10 = amr_cell_corners(icross,1+amr_ydim,1,index)
        ivt01 = amr_cell_corners(icross,1,1+amr_zdim,index)
        ivt11 = amr_cell_corners(icross,1+amr_ydim,1+amr_zdim,index)
     else
        if(amr_ydim.eq.1) then
           y0 = amr_finegrid_xi(iyy,2,0); y1 = amr_finegrid_xi(iyy+1,2,0)
           epsa = (cy-y0)/(y1-y0); epsa1 = 1.d0-epsa
           if((epsa.lt.-1d-6).or.(epsa.gt.1.000001d0)) stop 2091
        else
           epsa = 0.d0; epsa1 = 1.d0
        endif
        if(amr_zdim.eq.1) then
           z0 = amr_finegrid_xi(izz,3,0); z1 = amr_finegrid_xi(izz+1,3,0)
           epsb = (cz-z0)/(z1-z0); epsb1 = 1.d0-epsb
           if((epsb.lt.-1d-6).or.(epsb.gt.1.000001d0)) stop 2092
        else
           epsb = 0.d0; epsb1 = 1.d0
        endif
        iy_base = iyy - 1; iz_base = izz - 1
        ivt00 = ixx + (icross-1)*amr_xdim + (iy_base + iz_base*nny)*nnx
        ivt10 = ivt00 + amr_ydim*nnx
        ivt01 = ivt00 + amr_zdim*nny*nnx
        ivt11 = ivt10 + amr_zdim*nny*nnx
     endif
  case(3,4)
     if(amr_tree_present) then
        if(amr_xdim.eq.1) then
           x0 = amr_finegrid_xi(a%ixyzf(1),1,a%level)
           x1 = amr_finegrid_xi(a%ixyzf(1)+1,1,a%level)
           epsa = (cx-x0)/(x1-x0); epsa1 = 1.d0-epsa
           if((epsa.lt.-1d-6).or.(epsa.gt.1.000001d0)) stop 2091
        else
           epsa = 0.d0; epsa1 = 1.d0
        endif
        if(amr_zdim.eq.1) then
           z0 = amr_finegrid_xi(a%ixyzf(3),3,a%level)
           z1 = amr_finegrid_xi(a%ixyzf(3)+1,3,a%level)
           epsb = (cz-z0)/(z1-z0); epsb1 = 1.d0-epsb
           if((epsb.lt.-1d-6).or.(epsb.gt.1.000001d0)) stop 2092
        else
           epsb = 0.d0; epsb1 = 1.d0
        endif
        ivt00 = amr_cell_corners(1,icross-2,1,index)
        ivt10 = amr_cell_corners(1+amr_xdim,icross-2,1,index)
        ivt01 = amr_cell_corners(1,icross-2,1+amr_zdim,index)
        ivt11 = amr_cell_corners(1+amr_xdim,icross-2,1+amr_zdim,index)
     else
        if(amr_xdim.eq.1) then
           x0 = amr_finegrid_xi(ixx,1,0); x1 = amr_finegrid_xi(ixx+1,1,0)
           epsa = (cx-x0)/(x1-x0); epsa1 = 1.d0-epsa
           if((epsa.lt.-1d-6).or.(epsa.gt.1.000001d0)) stop 2091
        else
           epsa = 0.d0; epsa1 = 1.d0
        endif
        if(amr_zdim.eq.1) then
           z0 = amr_finegrid_xi(izz,3,0); z1 = amr_finegrid_xi(izz+1,3,0)
           epsb = (cz-z0)/(z1-z0); epsb1 = 1.d0-epsb
           if((epsb.lt.-1d-6).or.(epsb.gt.1.000001d0)) stop 2092
        else
           epsb = 0.d0; epsb1 = 1.d0
        endif
        iy_base = (iyy - 1) + (icross-3)*amr_ydim; iz_base = izz - 1
        ivt00 = ixx + (iy_base + iz_base*nny)*nnx
        ivt10 = ivt00 + amr_xdim
        ivt01 = ivt00 + amr_zdim*nny*nnx
        ivt11 = ivt10 + amr_zdim*nny*nnx
     endif
  case(5,6)
     if(amr_tree_present) then
        if(amr_xdim.eq.1) then
           x0 = amr_finegrid_xi(a%ixyzf(1),1,a%level)
           x1 = amr_finegrid_xi(a%ixyzf(1)+1,1,a%level)
           epsa = (cx-x0)/(x1-x0); epsa1 = 1.d0-epsa
           if((epsa.lt.-1d-6).or.(epsa.gt.1.000001d0)) stop 2091
        else
           epsa = 0.d0; epsa1 = 1.d0
        endif
        if(amr_ydim.eq.1) then
           y0 = amr_finegrid_xi(a%ixyzf(2),2,a%level)
           y1 = amr_finegrid_xi(a%ixyzf(2)+1,2,a%level)
           epsb = (cy-y0)/(y1-y0); epsb1 = 1.d0-epsb
           if((epsb.lt.-1d-6).or.(epsb.gt.1.000001d0)) stop 2092
        else
           epsb = 0.d0; epsb1 = 1.d0
        endif
        ivt00 = amr_cell_corners(1,1,icross-4,index)
        ivt10 = amr_cell_corners(1+amr_xdim,1,icross-4,index)
        ivt01 = amr_cell_corners(1,1+amr_ydim,icross-4,index)
        ivt11 = amr_cell_corners(1+amr_xdim,1+amr_ydim,icross-4,index)
     else
        if(amr_xdim.eq.1) then
           x0 = amr_finegrid_xi(ixx,1,0); x1 = amr_finegrid_xi(ixx+1,1,0)
           epsa = (cx-x0)/(x1-x0); epsa1 = 1.d0-epsa
           if((epsa.lt.-1d-6).or.(epsa.gt.1.000001d0)) stop 2091
        else
           epsa = 0.d0; epsa1 = 1.d0
        endif
        if(amr_ydim.eq.1) then
           y0 = amr_finegrid_xi(iyy,2,0); y1 = amr_finegrid_xi(iyy+1,2,0)
           epsb = (cy-y0)/(y1-y0); epsb1 = 1.d0-epsb
           if((epsb.lt.-1d-6).or.(epsb.gt.1.000001d0)) stop 2092
        else
           epsb = 0.d0; epsb1 = 1.d0
        endif
        iy_base = iyy - 1; iz_base = (izz - 1) + (icross-5)*amr_zdim
        ivt00 = ixx + (iy_base + iz_base*nny)*nnx
        ivt10 = ivt00 + amr_xdim
        ivt01 = ivt00 + amr_ydim*nnx
        ivt11 = ivt10 + amr_ydim*nnx
     endif
  case default
     return
  end select
  !
  ! Single bilinear weight calculation reused across all interpolated fields
  !
  w00 = epsb1 * epsa1
  w10 = epsb1 * epsa
  w01 = epsb  * epsa1
  w11 = epsb  * epsa
  if(inclstokes) then
     snu(1:4) = w00*sources_vertex_snu(ivt00,1:4) + w10*sources_vertex_snu(ivt10,1:4) + &
                w01*sources_vertex_snu(ivt01,1:4) + w11*sources_vertex_snu(ivt11,1:4)
  else
     snu(1) = w00*sources_vertex_snu(ivt00,1) + w10*sources_vertex_snu(ivt10,1) + &
              w01*sources_vertex_snu(ivt01,1) + w11*sources_vertex_snu(ivt11,1)
  endif
  anu = w00*sources_vertex_anu(ivt00) + w10*sources_vertex_anu(ivt10) + &
        w01*sources_vertex_anu(ivt01) + w11*sources_vertex_anu(ivt11)
  if(sources_catch_doppler_line) then
     dpl_out = w00*sources_vertex_doppler(ivt00) + w10*sources_vertex_doppler(ivt10) + &
               w01*sources_vertex_doppler(ivt01) + w11*sources_vertex_doppler(ivt11)
     trb_out = w00*sources_vertex_turb(ivt00) + w10*sources_vertex_turb(ivt10) + &
               w01*sources_vertex_turb(ivt01) + w11*sources_vertex_turb(ivt11)
     tmp_out = w00*sources_vertex_temp(ivt00) + w10*sources_vertex_temp(ivt10) + &
               w01*sources_vertex_temp(ivt01) + w11*sources_vertex_temp(ivt11)
     do icnt=1,nact_in
        nup_out(icnt)   = w00*sources_vertex_line_nup(icnt,ivt00) + w10*sources_vertex_line_nup(icnt,ivt10) + &
                          w01*sources_vertex_line_nup(icnt,ivt01) + w11*sources_vertex_line_nup(icnt,ivt11)
        ndown_out(icnt) = w00*sources_vertex_line_ndown(icnt,ivt00) + w10*sources_vertex_line_ndown(icnt,ivt10) + &
                          w01*sources_vertex_line_ndown(icnt,ivt01) + w11*sources_vertex_line_ndown(icnt,ivt11)
     enddo
  endif
end subroutine sources_find_srcalp_interpol




end module sources_module
