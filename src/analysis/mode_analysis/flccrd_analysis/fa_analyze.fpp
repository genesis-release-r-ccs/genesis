!--------1---------2---------3---------4---------5---------6---------7---------8
!
!  Module   fa_analyze_mod
!> @brief   run analyzing trajectories
!! @authors Norio Takase (NT), Tomoaki Yagi (TY)
!
!  (c) Copyright 2014 RIKEN. All rights reserved.
!
!--------1---------2---------3---------4---------5---------6---------7---------8

#ifdef HAVE_CONFIG_H
#include "../../../config.h"
#endif

module fa_analyze_mod

  use fa_option_str_mod
  use fitting_mod
  use fileio_trj_mod
  use fitting_str_mod
  use trajectory_str_mod
  use output_str_mod
  use input_str_mod
  use molecules_mod
  use molecules_str_mod
  use measure_mod, only: compute_dih
  use fileio_pdb_mod
  use fileio_mod
  use messages_mod
  use constants_mod

  implicit none
  private

  ! subroutines
  public  :: analyze
  private :: analyze_pca
  private :: analyze_tica_cartesian
  private :: analyze_tica_dihedral
  private :: write_feature_mean
  private :: output_tica_cartesian
  private :: output_tica_dihedral
  private :: sum_tica_cartesian_covariance
  private :: sum_tica_dihedral_covariance
  private :: assign_mass
  private :: sum_vcv_matrix
  private :: out_vcv_matrix

contains

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze
  !> @brief        dispatch coordinate fluctuation analysis by mode
  !! @authors      NT, TY
  !! @param[inout] molecule   : molecule information
  !! @param[inout] trj_list   : trajectory file list information
  !! @param[inout] trajectory : trajectory information
  !! @param[inout] fitting    : fitting information
  !! @param[inout] option     : option information
  !! @param[inout] input      : input information
  !! @param[inout] output     : output information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine analyze(molecule, trj_list, trajectory, fitting, option, &
                     input, output)

    ! formal arguments
    type(s_molecule),        intent(inout) :: molecule
    type(s_trj_list),        intent(inout) :: trj_list
    type(s_trajectory),      intent(inout) :: trajectory
    type(s_fitting),         intent(inout) :: fitting
    type(s_option),          intent(inout) :: option
    type(s_input),           intent(inout) :: input
    type(s_output),          intent(inout) :: output

    select case (trim(option%mode))
    case ('PCA')
      if (option%coordinate /= 'cartesian') &
        call error_msg('Analyze> PCA requires coordinate=cartesian.')
      if (len_trim(option%ticafile) > 0 .or. &
          len_trim(option%meanfile) > 0) &
        call error_msg('Analyze> ticafile/meanfile require mode=TICA.')
      call analyze_pca(molecule, trj_list, trajectory, fitting, option, &
                       input, output)
    case ('TICA')
      if (len_trim(output%pcafile) == 0 .or. &
          len_trim(option%ticafile) == 0 .or. &
          len_trim(option%meanfile) == 0) &
        call error_msg('Analyze> OUTPUT pcafile, ticafile, meanfile required.')
      ! Validate lagged-pair sampling before either TICA calculation starts.
      if (option%time_lag < 0) &
        call error_msg('Analyze> time_lag must be nonnegative.')
      if (any(trj_list%ana_periods <= 0)) &
        call error_msg('Analyze> ana_period must be positive.')
      if (.not. any(trj_list%md_steps > option%time_lag)) &
        call error_msg('Analyze> no trajectory is longer than time_lag.')

      select case (option%coordinate)
      case ('cartesian')
        call analyze_tica_cartesian(molecule, trj_list, trajectory, fitting, option, &
                                     input, output)
      case ('dihedral')
        call analyze_tica_dihedral(trj_list, trajectory, option, output)
      case default
        call error_msg('Analyze> coordinate must be cartesian or dihedral.')
      end select
    case default
      call error_msg('Analyze> mode must be PCA or TICA.')
    end select

    return

  end subroutine analyze

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze_pca
  !> @brief        run analyzing trajectories
  !! @authors      NT, TY
  !! @param[inout] molecule   : molecule information
  !! @param[inout] trj_list   : trajectory file list information
  !! @param[inout] trajectory : trajectory information
  !! @param[inout] fitting    : fitting information
  !! @param[inout] option     : option information
  !! @param[inout] input      : input information
  !! @param[inout] output     : output information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine analyze_pca(molecule, trj_list, trajectory, fitting, option, &
                     input, output)

    ! formal arguments
    type(s_molecule),        intent(inout) :: molecule
    type(s_trj_list),        intent(inout) :: trj_list
    type(s_trajectory),      intent(inout) :: trajectory
    type(s_fitting),         intent(inout) :: fitting
    type(s_option),          intent(inout) :: option
    type(s_input),           intent(inout) :: input
    type(s_output),          intent(inout) :: output

    ! local variables
    type(s_pdb)              :: pdb_in
    type(s_trj_file)         :: trj_in
    real(wp)                 :: nstru_r
    integer                  :: natom, ntraj, nsela, nself, nvcv, nstru
    integer                  :: iatom, itraj, isel, istep
    integer                  :: i, j, alloc_stat

    real(wp), allocatable  :: sqrt_mass (:)
    real(wp), allocatable  :: ave_coord (:,:)
    real(wp), allocatable  :: aft_coord (:,:)
    real(wp), allocatable  :: trj_coord (:,:)
    real(wp), allocatable  :: vcv_vector(:)
    real(wp), allocatable  :: vcv_matrix(:,:)


    if (option%check_only) &
      return

    natom = molecule%num_atoms
    ntraj = size(trj_list%md_steps)
    nsela = size(option%analysis_atom%idx)
    nself = size(fitting%fitting_atom%idx)
    if (option%vcv_matrix == VcvMatrixGlobal) then
      nvcv = nsela * 3
    else
      nvcv = nself * 3
    end if

    ! allocate memory
    !
    allocate(sqrt_mass (natom),   &
             ave_coord (3,natom), &
             aft_coord (3,natom), &
             trj_coord (3,natom), &
             vcv_vector(nvcv),    &
             vcv_matrix(nvcv, nvcv), stat=alloc_stat)
    if (alloc_stat /= 0) &
      call error_msg_alloc

    ! prepare data
    !

    ! setup mass
    if (fitting%mass_weight) then
      call assign_mass(molecule)
    end if

    if (fitting%mass_weight) then
      do iatom = 1, natom
        sqrt_mass(iatom) = sqrt(molecule%mass(iatom))
      end do
    else
      do iatom = 1, natom
        sqrt_mass(iatom) = 1.0_wp
      end do
    end if

    ! setup average coordintes
    !
    call input_pdb(input%pdb_avefile, pdb_in)

    if (nsela /= size(pdb_in%atom_name)) &
      call error_msg('Analyze> different count between pdb_avefile atom '// &
                     'and analysis_atom selection.')

    do isel = 1, nsela
      iatom = option%analysis_atom%idx(isel)
      ave_coord(1:3,iatom) = pdb_in%atom_coord(1:3,isel) * sqrt_mass(iatom)
    end do

    call dealloc_pdb_all(pdb_in)

    ! setup fitted average coordinates
    !
    call input_pdb(input%pdb_aftfile, pdb_in)

    if (nself /= size(pdb_in%atom_name)) &
      call error_msg('Analyze> different count between pdb_aftfile atom '// &
                     'and fitting_atom selection.')

    do isel = 1, nself
      iatom = fitting%fitting_atom%idx(isel)
      aft_coord(1:3,iatom) = pdb_in%atom_coord(1:3,isel) * sqrt_mass(iatom)
    end do

    call dealloc_pdb_all(pdb_in)

    ! setup vcv matrix
    !
    do i = 1, nvcv
      vcv_vector(i) = 0.0_wp
      do j = 1, nvcv
        vcv_matrix(i, j) = 0.0_wp
      end do
    end do

    ! analysis loop
    !
    nstru = 0
    do itraj = 1, ntraj

      call open_trj(trj_in, &
                    trj_list%filenames(itraj), &
                    trj_list%trj_format,       &
                    trj_list%trj_type, IOFileInput)

      do istep = 1, trj_list%md_steps(itraj)

        call read_trj(trj_in, trajectory)

        if (mod(istep, trj_list%ana_periods(itraj)) == 0) then

          nstru = nstru + 1
          write(MsgOut,*) '      number of structures = ', nstru

          ! geometrical fitting
          !
          call run_fitting(fitting,             &
                           molecule%atom_coord, &
                           trajectory%coord,    &
                           trajectory%coord)

          ! mass-weighted fitting
          !
          do iatom = 1, natom
            trj_coord(1:3,iatom) = trajectory%coord(1:3,iatom)*sqrt_mass(iatom)
          end do

          call run_fitting(fitting,   &
                           aft_coord, &
                           trj_coord, &
                           trj_coord)

          if (option%vcv_matrix == VcvMatrixGlobal) then

            call sum_vcv_matrix(option%analysis_atom%idx, &
                                trj_coord, &
                                ave_coord, &
                                vcv_vector, vcv_matrix)
          else

            call sum_vcv_matrix(fitting%fitting_atom%idx, &
                                trj_coord, &
                                aft_coord, &
                                vcv_vector, vcv_matrix)
          end if

        end if

      end do

      call close_trj(trj_in)

    end do


    ! make the varience-covarience matrix
    !
    nstru_r = real(nstru, wp)
    
    do i = 1, nvcv
      do j = 1, nvcv
        vcv_matrix(i,j) = vcv_matrix(i,j) / nstru_r
      end do
    end do


    ! output RMS deviation and Varience-covarience matrix
    !
    write(MsgOut,*) 'INFO> output RMSF and VCV Matrix'
    write(MsgOut,*) ' '

    if (option%vcv_matrix == VcvMatrixGlobal) then

      call out_vcv_matrix(output,   &
                          molecule, &
                          option%analysis_atom%idx, &
                          sqrt_mass, &
                          vcv_matrix)

    else

      call out_vcv_matrix(output,   &
                          molecule, &
                          fitting%fitting_atom%idx, &
                          sqrt_mass, &
                          vcv_matrix)

    end if


    ! Output summary
    !
    write(MsgOut,'(A)') 'Analyze> Detailed information in the output files'
    write(MsgOut,'(A)') ''
    write(MsgOut,'(A)') '  [rmsfile] ' // trim(output%rmsfile)
    write(MsgOut,'(A)') '    Column 1: Index of the analysis atom'
    write(MsgOut,'(A)') '    Column 2: Residue number of the analysis atom'
    write(MsgOut,'(A)') '    Column 3: Atom name of the analysis atom'
    write(MsgOut,'(A)') '    Column 4: Root-mean-square fluctuation (RMSF)(angstrom)'
    write(MsgOut,'(A)') '    Column 5: B-factor ([(8*PI^2)/3]*(RMSF)^2)'
    write(MsgOut,'(A)') ''


    ! deallocate memory
    !
    deallocate(vcv_matrix, vcv_vector, &
               trj_coord, aft_coord, ave_coord, sqrt_mass)

    return

  end subroutine analyze_pca

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    assign_mass
  !> @brief        assign mass
  !! @authors      NT
  !! @param[inout] molecule   : molecule information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine assign_mass(molecule)

    ! parameters
    real(wp),                parameter     :: MassH   =  1.008000_wp
    real(wp),                parameter     :: MassC   = 12.011000_wp
    real(wp),                parameter     :: MassN   = 14.007000_wp
    real(wp),                parameter     :: MassO   = 15.999000_wp
    real(wp),                parameter     :: MassS   = 32.060000_wp
    real(wp),                parameter     :: MassP   = 30.974000_wp
    real(wp),                parameter     :: MassMG  = 24.305000_wp
    real(wp),                parameter     :: MassZN  = 65.370000_wp

    ! formal arguments
    type(s_molecule),        intent(inout) :: molecule

    ! local variables
    integer                  :: i


    write(MsgOut,'(a)'),      'WARNING: atom mass is not assigned.'
    write(MsgOut,'(a)'),      '   uses default mass.'
    write(MsgOut,'(a,f9.6)')  '      1) H   : ', MassH
    write(MsgOut,'(a,f9.6)')  '      2) C   : ', MassC
    write(MsgOut,'(a,f9.6)')  '      3) N   : ', MassN
    write(MsgOut,'(a,f9.6)')  '      4) O   : ', MassO
    write(MsgOut,'(a,f9.6)')  '      5) S   : ', MassS
    write(MsgOut,'(a,f9.6)')  '      6) P   : ', MassP
    write(MsgOut,'(a,f9.6)')  '      7) MG  : ', MassMG
    write(MsgOut,'(a,f9.6)')  '      8) ZN  : ', MassZN


    do i = 1, molecule%num_atoms

      if (molecule%atom_name(i)(1:1) == 'H') then
        molecule%mass(i) = MassH
      else if (molecule%atom_name(i)(1:1) == 'C') then
        molecule%mass(i) = MassC
      else if (molecule%atom_name(i)(1:1) == 'N') then
        molecule%mass(i) = MassN
      else if (molecule%atom_name(i)(1:1) == 'O') then
        molecule%mass(i) = MassO
      else if (molecule%atom_name(i)(1:1) == 'S') then
        molecule%mass(i) = MassS
      else if (molecule%atom_name(i)(1:1) == 'P') then
        molecule%mass(i) = MassP
      else if (molecule%atom_name(i)(1:2) == 'MG') then
        molecule%mass(i) = MassMG
      else if (molecule%atom_name(i)(1:2) == 'ZN') then
        molecule%mass(i) = MassZN
      else
        write(MsgOut,'(a,a)') 'Assign_Mass> Unknown atom :', &
             molecule%atom_name(i)
      end if

    end do

    write(MsgOut,'(a)') ''

    return

  end subroutine assign_mass

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    sum_vcv_matrix
  !> @brief        sum vcv matrix
  !! @authors      NT
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine sum_vcv_matrix(idx, trj_coord, ave_coord, vcv_vector, vcv_matrix)

    ! formal arguments
    integer,                 intent(in)    :: idx(:)
    real(wp),                intent(in)    :: trj_coord(:,:)
    real(wp),                intent(in)    :: ave_coord(:,:)
    real(wp),                intent(inout) :: vcv_vector(:)
    real(wp),                intent(inout) :: vcv_matrix(:,:)

    ! local variables
    integer                  :: i, j, iatom, nsel


    nsel = size(idx)

    do i = 1, nsel
      iatom = idx(i)
      vcv_vector(3*(i-1)+1) = trj_coord(1,iatom) - ave_coord(1,iatom)
      vcv_vector(3*(i-1)+2) = trj_coord(2,iatom) - ave_coord(2,iatom)
      vcv_vector(3*(i-1)+3) = trj_coord(3,iatom) - ave_coord(3,iatom)
    end do

    do i = 1, nsel * 3
      do j = 1, nsel * 3
        vcv_matrix(i,j) = vcv_matrix(i,j) + vcv_vector(i)*vcv_vector(j)
      end do
    end do

    return

  end subroutine sum_vcv_matrix

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    out_vcv_matrix
  !> @brief        output vcv matrix
  !! @authors      NT
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine out_vcv_matrix(output, molecule, idx, sqrt_mass, vcv_matrix)

    ! formal arguments
    type(s_output),          intent(in)    :: output
    type(s_molecule),        intent(in)    :: molecule
    integer,                 intent(in)    :: idx(:)
    real(wp),                intent(in)    :: sqrt_mass(:)
    real(wp),                intent(inout) :: vcv_matrix(:,:)

    ! local variables
    real(wp)                 :: ttl_mass, chk_msf, bfct
    integer                  :: pca_out, rms_out, vcv_out, crs_out
    integer                  :: iatom, jatom, ires, jres, isel, jsel
    integer                  :: nsel, nvcv, nres, maxres, minres
    integer                  :: i, j, k, alloc_stat

    integer,     allocatable :: resno(:)
    real(wp),    allocatable :: rmsf(:), vcvmat2(:,:), crsmat2(:,:)


    call open_file(pca_out, output%pcafile, IOFileOutputNew)
    call open_file(rms_out, output%rmsfile, IOFileOutputNew)
    call open_file(vcv_out, output%vcvfile, IOFileOutputNew)
    call open_file(crs_out, output%crsfile, IOFileOutputNew)

    nsel = size(idx)

    allocate(rmsf(nsel), resno(nsel), stat=alloc_stat)
    if (alloc_stat /= 0) &
       call error_msg_alloc


    ! output Varience-covarience matrix

    write(MsgOut,*) 'Out_Vcvmat> output Varience-Covarience Matrix'
    write(MsgOut,*) ' '

    ttl_mass = 0.0_wp
    do isel = 1, nsel
      iatom = idx(isel)
      ttl_mass = ttl_mass + sqrt_mass(iatom)**2
    end do

    nvcv = nsel * 3
    chk_msf = 0.0_wp

    write(pca_out,*) nsel
    do i = 1, nvcv
      do j = 1, nvcv
        write(pca_out,*) vcv_matrix(i,j)
      end do
      chk_msf = chk_msf + vcv_matrix(i,i)
    end do

    write(MsgOut,*) 'Out_Vcvmat> rmsf = ', chk_msf, sqrt(chk_msf/ttl_mass)
    write(MsgOut,*) ' '
  
    ! output Rms.fluctuation

    write(MsgOut,*) 'Out_Vcvmat> output RMS fluctuation'
    write(MsgOut,*) ' '

    do i = 1, nsel
      rmsf(i) = 0.0_wp
    end do

    do i = 1, nvcv
      isel = (i - 1) / 3 + 1
      rmsf(isel) = rmsf(isel) + vcv_matrix(i,i)

      if (mod(i,3) == 0) then
        iatom = idx(isel)
        rmsf(isel) = rmsf(isel) / sqrt_mass(iatom)**2

        bfct = rmsf(isel) * (8.0_wp / 3.0_wp) * PI**2
        write(rms_out, '(2(i5,1x),a4,1x,2(f8.3,1x))') &
              isel,                       &
              molecule%residue_no(iatom), &
              molecule%atom_name(iatom),  &
              sqrt(rmsf(isel)), bfct
      end if
    end do

    ! output Varience-covarience matrix and Cross-correlation matrix for plot
    
    write(MsgOut,*) 'Out_Vcvmat> output Varience-Covarience matrix'
    write(MsgOut,*) ' '

    nres   = 0   
    maxres = 0
    minres = 999999

    do isel = 1, nsel
      iatom = idx(isel)
      if (molecule%atom_name(iatom) == 'CA') then
        nres = nres + 1
        resno(nres) = molecule%residue_no(iatom)
        maxres = max(resno(nres), maxres)
        minres = min(resno(nres), minres)
      end if
    end do

    if (minres > 1) minres = 1

    allocate(vcvmat2(minres:maxres,minres:maxres), &
             crsmat2(minres:maxres,minres:maxres), &
             stat=alloc_stat)

    if (alloc_stat /= 0) &
      call error_msg_alloc

    vcvmat2(:,:) = 0.0_wp
    crsmat2(:,:) = 0.0_wp

    do isel = 1, nsel
      do jsel = 1, nsel

        iatom = idx(isel)  
        jatom = idx(jsel)  

        if((molecule%atom_name(iatom) == 'CA').and. &
           (molecule%atom_name(jatom) == 'CA')) then 

          ires = molecule%residue_no(iatom)
          jres = molecule%residue_no(jatom)

          do k = 1, 3

            i = 3 * (isel - 1) + k
            j = 3 * (jsel - 1) + k

            vcvmat2(ires,jres) = vcvmat2(ires,jres) + &
                 vcv_matrix(i,j) / (sqrt_mass(iatom)*sqrt_mass(jatom))
          end do

          crsmat2(ires,jres) = &
               vcvmat2(ires,jres) / sqrt(rmsf(isel) * rmsf(jsel))

        end if
      end do
    end do

    do ires = 1, nres
      write(vcv_out,'(1000(f8.3,1x))') &
           (vcvmat2(resno(ires),resno(jres)), jres=1, nres)
      write(crs_out,'(1000(f8.3,1x))') &
           (crsmat2(resno(ires),resno(jres)), jres=1, nres)
    end do


    deallocate(rmsf, vcvmat2, crsmat2, resno)

    call close_file(pca_out)
    call close_file(rms_out)
    call close_file(vcv_out)
    call close_file(crs_out)

    return

  end subroutine out_vcv_matrix

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    sum_tica_cartesian_covariance
  !> @brief        accumulate Cartesian C0 and time-lagged covariance
  !! @authors      NT, TY
  !! @param[in] idx : selected atom indices in feature order
  !! @param[in] trj_coord : later-frame fitted coordinates with analysis mass
  !!                 weighting
  !! @param[in] trj_lagged_coord : earlier-frame fitted coordinates with the
  !!                 same mass weighting
  !! @param[in] ave_coord : centering coordinates in the same fitting and
  !!                 mass-weighting frame
  !! @param[inout] vcv_vector : work vector of current coordinate displacements
  !! @param[inout] vcv_lagged_vector : work vector of lagged coordinate
  !!                 displacements
  !! @param[inout] vcv_matrix : accumulated endpoint displacement outer
  !!                 products
  !! @param[inout] tica_matrix : accumulated lagged displacement cross products
  !! @param[inout] mean_sum : optional accumulated midpoint displacements from
  !!                 the reference
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine sum_tica_cartesian_covariance(idx, trj_coord, trj_lagged_coord, ave_coord, vcv_vector, vcv_lagged_vector, vcv_matrix, tica_matrix, mean_sum)

    ! formal arguments
    integer,                 intent(in)    :: idx(:)
    real(wp),                intent(in)    :: trj_coord(:,:)
    real(wp),                intent(in)    :: trj_lagged_coord(:,:)
    real(wp),                intent(in)    :: ave_coord(:,:)
    real(wp),                intent(inout) :: vcv_vector(:)
    real(wp),                intent(inout) :: vcv_lagged_vector(:)
    real(wp),                intent(inout) :: vcv_matrix(:,:)
    real(wp),                intent(inout) :: tica_matrix(:,:)
    real(wp), optional, intent(inout) :: mean_sum(:)

    ! local variables
    integer                  :: i, j, iatom, nsel


    nsel = size(idx)

    do i = 1, nsel
      iatom = idx(i)
      vcv_vector(3*(i-1)+1) = trj_coord(1,iatom) - ave_coord(1,iatom)
      vcv_vector(3*(i-1)+2) = trj_coord(2,iatom) - ave_coord(2,iatom)
      vcv_vector(3*(i-1)+3) = trj_coord(3,iatom) - ave_coord(3,iatom)
    end do

    do i = 1, nsel
      iatom = idx(i)
      vcv_lagged_vector(3*(i-1)+1) = trj_lagged_coord(1,iatom) - ave_coord(1,iatom)
      vcv_lagged_vector(3*(i-1)+2) = trj_lagged_coord(2,iatom) - ave_coord(2,iatom)
      vcv_lagged_vector(3*(i-1)+3) = trj_lagged_coord(3,iatom) - ave_coord(3,iatom)
    end do

    if (present(mean_sum)) mean_sum = mean_sum + &
      0.5_wp*(vcv_vector + vcv_lagged_vector)

    do i = 1, nsel * 3
      do j = 1, nsel * 3
        vcv_matrix(i,j) = vcv_matrix(i,j) + 0.5_wp * &
          (vcv_vector(i)*vcv_vector(j) + vcv_lagged_vector(i)*vcv_lagged_vector(j))
        tica_matrix(i,j) = tica_matrix(i,j) + vcv_lagged_vector(i)*vcv_vector(j)
      end do
    end do

    return

  end subroutine sum_tica_cartesian_covariance

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    write_feature_mean
  !> @brief        write the training mean to the explicit OUTPUT meanfile
  !! @authors      TY
  !! @param[in] filename : explicit OUTPUT meanfile path
  !! @param[in] mean : training mean in covariance and eigenvector feature
  !!                 order
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine write_feature_mean(filename, mean)

    character(*), intent(in) :: filename
    real(wp),     intent(in) :: mean(:)

    integer                 :: unit


    call open_file(unit, filename, IOFileOutputNew)
    write(unit, *) size(mean)
    write(unit, *) mean
    call close_file(unit)
    write(MsgOut, '(A,A)') 'Write_Mean> Training mean: ', trim(filename)
    write(MsgOut, '(A)') &
      'Write_Mean> Use this path as INPUT meanfile in mode=TICA projection.'

    return

  end subroutine write_feature_mean

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    output_tica_cartesian
  !> @brief        write Cartesian TICA covariances and requested diagnostics
  !! @authors      NT, TY
  !! @param[in] ticafile : time-lagged covariance output path
  !! @param[in] output : covariance and optional diagnostic output paths
  !! @param[in] molecule : molecular topology, reference coordinates and atom
  !!                 masses
  !! @param[in] idx : selected atom indices in feature order
  !! @param[in] sqrt_mass : square roots of atom masses, or ones without mass
  !!                 weighting
  !! @param[in] vcv_matrix : zero-lag coordinate covariance matrix
  !! @param[in] tica_matrix : lagged coordinate covariance matrix
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine output_tica_cartesian(output, ticafile, molecule, idx, sqrt_mass, vcv_matrix, tica_matrix)
    character(*), intent(in) :: ticafile
    type(s_output), intent(in) :: output
    type(s_molecule), intent(in) :: molecule
    integer, intent(in) :: idx(:)
    real(wp), intent(in) :: sqrt_mass(:)
    real(wp), intent(in) :: vcv_matrix(:,:), tica_matrix(:,:)

    integer :: pca_out, tica_out, rms_out, vcv_out, crs_out
    integer :: nsel, nvcv, i, j, k, isel, jsel, iatom, jatom
    integer :: nres, ires, jres, minres, maxres, alloc_stat
    logical :: write_rms, write_vcv, write_crs
    real(wp) :: bfct
    integer, allocatable :: resno(:)
    real(wp), allocatable :: rmsf(:), vcvmat2(:,:), crsmat2(:,:)

    write_rms = len_trim(output%rmsfile) > 0
    write_vcv = len_trim(output%vcvfile) > 0
    write_crs = len_trim(output%crsfile) > 0
    nsel = size(idx)
    nvcv = 3*nsel

    call open_file(pca_out, output%pcafile, IOFileOutputNew)
    call open_file(tica_out, ticafile, IOFileOutputNew)
    write(pca_out,*) nsel
    write(pca_out,*) nvcv
    write(tica_out,*) nsel
    write(tica_out,*) nvcv
    do i = 1, nvcv
      do j = 1, nvcv
        write(pca_out,*) 0.5_wp*(vcv_matrix(i,j)+vcv_matrix(j,i))
        write(tica_out,*) 0.5_wp*(tica_matrix(i,j)+tica_matrix(j,i))
      end do
    end do
    call close_file(pca_out)
    call close_file(tica_out)

    ! Atom variances are needed for RMSF output and correlation normalization.
    if (write_rms .or. write_crs) then
      allocate(rmsf(nsel), stat=alloc_stat)
      if (alloc_stat /= 0) call error_msg_alloc
      rmsf = 0.0_wp
      if (write_rms) call open_file(rms_out, output%rmsfile, IOFileOutputNew)
      do i = 1, nvcv
        isel = (i-1)/3+1
        rmsf(isel) = rmsf(isel)+vcv_matrix(i,i)
        if (mod(i,3) == 0) then
          iatom = idx(isel)
          rmsf(isel) = rmsf(isel)/sqrt_mass(iatom)**2
          if (write_rms) then
            bfct = rmsf(isel)*(8.0_wp/3.0_wp)*PI**2
            write(rms_out, '(2(i5,1x),a4,1x,2(f8.3,1x))') &
              isel, molecule%residue_no(iatom), molecule%atom_name(iatom), &
              sqrt(rmsf(isel)), bfct
          end if
        end if
      end do
      if (write_rms) call close_file(rms_out)
    end if

    ! Build residue matrices only when a covariance or correlation plot is requested.
    if (write_vcv .or. write_crs) then
      allocate(resno(nsel), stat=alloc_stat)
      if (alloc_stat /= 0) call error_msg_alloc
      nres = 0
      maxres = 0
      minres = 999999
      do isel = 1, nsel
        iatom = idx(isel)
        if (molecule%atom_name(iatom) == 'CA') then
          nres = nres+1
          resno(nres) = molecule%residue_no(iatom)
          maxres = max(resno(nres),maxres)
          minres = min(resno(nres),minres)
        end if
      end do
      if (minres > 1) minres = 1
      allocate(vcvmat2(minres:maxres,minres:maxres), stat=alloc_stat)
      if (alloc_stat /= 0) call error_msg_alloc
      vcvmat2 = 0.0_wp
      if (write_crs) then
        allocate(crsmat2(minres:maxres,minres:maxres), stat=alloc_stat)
        if (alloc_stat /= 0) call error_msg_alloc
        crsmat2 = 0.0_wp
      end if
      do isel = 1, nsel
        do jsel = 1, nsel
          iatom = idx(isel)
          jatom = idx(jsel)
          if (molecule%atom_name(iatom) == 'CA' .and. &
              molecule%atom_name(jatom) == 'CA') then
            ires = molecule%residue_no(iatom)
            jres = molecule%residue_no(jatom)
            do k = 1, 3
              i = 3*(isel-1)+k
              j = 3*(jsel-1)+k
              vcvmat2(ires,jres) = vcvmat2(ires,jres) &
                +vcv_matrix(i,j)/(sqrt_mass(iatom)*sqrt_mass(jatom))
            end do
            if (write_crs) &
              crsmat2(ires,jres) = vcvmat2(ires,jres)/sqrt(rmsf(isel)*rmsf(jsel))
          end if
        end do
      end do
      if (write_vcv) call open_file(vcv_out, output%vcvfile, IOFileOutputNew)
      if (write_crs) call open_file(crs_out, output%crsfile, IOFileOutputNew)
      do ires = 1, nres
        if (write_vcv) write(vcv_out, '(1000(f10.6,1x))') &
          (vcvmat2(resno(ires),resno(jres)), jres=1,nres)
        if (write_crs) write(crs_out, '(1000(f10.6,1x))') &
          (crsmat2(resno(ires),resno(jres)), jres=1,nres)
      end do
      if (write_vcv) call close_file(vcv_out)
      if (write_crs) call close_file(crs_out)
      deallocate(resno,vcvmat2)
      if (write_crs) deallocate(crsmat2)
    end if
    if (allocated(rmsf)) deallocate(rmsf)

  end subroutine output_tica_cartesian

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    sum_tica_dihedral_covariance
  !> @brief        accumulate dihedral-feature C0 and time-lagged covariance
  !! @authors      TY
  !! @param[in] idx : selected atom indices in feature order
  !! @param[in] trj_dih : current-frame cos/sin torsion features
  !! @param[in] trj_lagged_dih : earlier-frame cos/sin torsion features
  !! @param[in] ave_dih : training mean of the cos/sin torsion features
  !! @param[inout] vcv_dih_vector : work vector of centered current-frame
  !!                 torsion features
  !! @param[inout] vcv_dih_lagged_vector : work vector of centered
  !!                 earlier-frame torsion features
  !! @param[inout] vcv_dih_matrix : accumulated endpoint feature outer
  !!                 products, before normalization
  !! @param[inout] tica_dih_matrix : accumulated lagged feature cross products,
  !!                 before normalization
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine sum_tica_dihedral_covariance(idx, trj_dih, trj_lagged_dih, ave_dih, vcv_dih_vector, vcv_dih_lagged_vector, vcv_dih_matrix, tica_dih_matrix)

    ! formal arguments
    integer,                 intent(in)    :: idx(:)
    real(wp),                intent(in)    :: ave_dih(:)
    real(wp),                intent(in)    :: trj_dih(:)
    real(wp),                intent(in)    :: trj_lagged_dih(:)
    real(wp),                intent(inout) :: vcv_dih_vector(:)
    real(wp),                intent(inout) :: vcv_dih_lagged_vector(:)
    real(wp),                intent(inout) :: vcv_dih_matrix(:,:)
    real(wp),                intent(inout) :: tica_dih_matrix(:,:)

    ! local variables
    integer                  :: i, j, nsel

    nsel = size(idx)

    do i = 1, (nsel-3)*2

      vcv_dih_vector(i)        = trj_dih(i) - ave_dih(i)
      vcv_dih_lagged_vector(i) = trj_lagged_dih(i) -ave_dih(i)

    end do

    do i = 1, (nsel-3)*2
      do j = 1, (nsel-3)*2
        vcv_dih_matrix(i,j) = vcv_dih_matrix(i,j) + 0.5_wp * &
          (vcv_dih_vector(i)*vcv_dih_vector(j) + vcv_dih_lagged_vector(i)*vcv_dih_lagged_vector(j))
        tica_dih_matrix(i,j) = tica_dih_matrix(i,j) + vcv_dih_lagged_vector(i)*vcv_dih_vector(j)
      end do
    end do

    return

  end subroutine sum_tica_dihedral_covariance

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    output_tica_dihedral
  !> @brief        write torsion covariances and requested feature diagnostics
  !! @authors      NT, TY
  !! @param[in] ticafile : time-lagged covariance output path
  !! @param[inout] output : covariance and optional diagnostic output
  !!                 paths
  !! @param[in] idx : selected atom indices in feature order
  !! @param[inout] vcv_dih_matrix : zero-lag covariance of the cos/sin torsion
  !!                 features
  !! @param[inout] tica_dih_matrix : lagged covariance of the cos/sin torsion
  !!                 features
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine output_tica_dihedral(output, ticafile, idx, vcv_dih_matrix, tica_dih_matrix)
    character(*), intent(in) :: ticafile
    type(s_output), intent(inout) :: output
    integer, intent(in) :: idx(:)
    real(wp), intent(inout) :: vcv_dih_matrix(:,:), tica_dih_matrix(:,:)
    integer :: pca_out, tica_out, unit, n, i, j
    real(wp) :: denom

    n = (size(idx)-3)*2
    call open_file(pca_out, output%pcafile, IOFileOutputNew)
    call open_file(tica_out, ticafile, IOFileOutputNew)
    write(pca_out,*) size(idx)
    write(pca_out,*) n
    write(tica_out,*) size(idx)
    write(tica_out,*) n
    do i = 1, n
      do j = 1, n
        write(pca_out,*) 0.5_wp*(vcv_dih_matrix(i,j)+vcv_dih_matrix(j,i))
        write(tica_out,*) 0.5_wp*(tica_dih_matrix(i,j)+tica_dih_matrix(j,i))
      end do
    end do
    call close_file(pca_out)
    call close_file(tica_out)
    ! Dihedral features have no Cartesian atom/residue RMSF interpretation.
    ! Diagnostics are indexed by feature (cos1,sin1,cos2,sin2,...).
    if (len_trim(output%rmsfile) > 0) then
      call open_file(unit, output%rmsfile, IOFileOutputNew)
      write(unit, '(A)') '# feature_index RMS (dimensionless cos/sin)'
      do i = 1, n
        write(unit,*) i, sqrt(max(vcv_dih_matrix(i,i),0.0_wp))
      end do
      call close_file(unit)
    end if
    if (len_trim(output%vcvfile) > 0) then
      call open_file(unit, output%vcvfile, IOFileOutputNew)
      do i = 1, n
        write(unit,*) vcv_dih_matrix(i,:)
      end do
      call close_file(unit)
    end if
    if (len_trim(output%crsfile) > 0) then
      call open_file(unit, output%crsfile, IOFileOutputNew)
      do i = 1, n
        do j = 1, n
          denom = sqrt(max(vcv_dih_matrix(i,i)*vcv_dih_matrix(j,j),0.0_wp))
          if (denom > 0.0_wp) then
            write(unit,*) vcv_dih_matrix(i,j)/denom
          else
            write(unit,*) 0.0_wp
          end if
        end do
      end do
      call close_file(unit)
    end if
    return

  end subroutine output_tica_dihedral

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze_tica_dihedral
  !> @brief        compute torsion feature means and covariances for TICA
  !! @authors      TY
  !! @param[inout] trj_list : trajectory paths, frame counts and frame-sampling
  !!                 periods
  !! @param[inout] trajectory : frame coordinate and box buffers updated while
  !!                 reading trajectories
  !! @param[inout] option : runtime analysis settings and selected atom indices
  !! @param[inout] output : covariance and optional diagnostic output
  !!                 paths
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine analyze_tica_dihedral(trj_list, trajectory, option, output)
    type(s_trj_list), intent(inout) :: trj_list
    type(s_trajectory), intent(inout) :: trajectory
    type(s_option), intent(inout) :: option
    type(s_output), intent(inout) :: output
    type(s_trj_file) :: trj_in
    integer :: nsela, n, itraj, istep, i, pass, count
    real(wp) :: angle
    real(wp), allocatable :: mean(:), x(:), y(:), v(:), vl(:), c0(:,:), ct(:,:), lag_features(:,:)

    if (option%check_only) return
    nsela = size(option%analysis_atom%idx)
    if (nsela < 4) call error_msg('Analyze> dihedral analysis requires at least four atoms.')
    if (option%vcv_matrix /= VcvMatrixGlobal) &
      call error_msg('Analyze> dihedral analysis requires vcv_matrix=GLOBAL.')
    n = (nsela-3)*2
    allocate(mean(n), x(n), y(n), v(n), vl(n), c0(n,n), ct(n,n), lag_features(n,option%time_lag+1))
    mean = 0.0_wp
    c0 = 0.0_wp
    ct = 0.0_wp
    ! First pass estimates the shared mean over both endpoints of valid pairs.
    ! Second pass accumulates centered covariances, avoiding raw-moment cancellation.
    do pass = 1, 2
      count = 0
      do itraj = 1, size(trj_list%md_steps)
        if (trj_list%md_steps(itraj) <= option%time_lag) cycle
        call open_trj(trj_in, trj_list%filenames(itraj), trj_list%trj_format, trj_list%trj_type, IOFileInput)
        do istep = 1, trj_list%md_steps(itraj)
          call read_trj(trj_in, trajectory)
          ! Encode each consecutive four-atom torsion as cosine and sine.
          do i = 1, nsela-3
            angle = compute_dih(trajectory%coord(:,option%analysis_atom%idx(i)), &
                                trajectory%coord(:,option%analysis_atom%idx(i+1)), &
                                trajectory%coord(:,option%analysis_atom%idx(i+2)), &
                                trajectory%coord(:,option%analysis_atom%idx(i+3))) * PI/180.0_wp
            x(2*i-1) = cos(angle)
            x(2*i) = sin(angle)
          end do
          lag_features(:,mod(istep-1,option%time_lag+1)+1) = x
          if (istep <= option%time_lag) cycle
          if (mod(istep-option%time_lag-1,trj_list%ana_periods(itraj)) /= 0) cycle
          y = lag_features(:,mod(istep-option%time_lag-1,option%time_lag+1)+1)
          count = count + 1
          if (pass == 1) then
            mean = mean + 0.5_wp*(x+y)
          else
            call sum_tica_dihedral_covariance(option%analysis_atom%idx, x, y, mean, v, vl, c0, ct)
          end if
        end do
        call close_trj(trj_in)
      end do
      if (count == 0) call error_msg('Analyze> no valid lagged pairs.')
      if (pass == 1) mean = mean/real(count,wp)
    end do
    c0 = c0/real(count,wp)
    ct = ct/real(count,wp)
    call write_feature_mean(option%meanfile, mean)
    call output_tica_dihedral(output, option%ticafile, option%analysis_atom%idx, c0, ct)
    deallocate(mean, x, y, v, vl, c0, ct, lag_features)
    return

  end subroutine analyze_tica_dihedral

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze_tica_cartesian
  !> @brief        compute Cartesian covariance and lagged covariance for TICA
  !! @authors      NT, TY
  !! @param[inout] molecule : molecular topology, reference coordinates and
  !!                 atom masses
  !! @param[inout] trj_list : trajectory paths, frame counts and frame-sampling
  !!                 periods
  !! @param[inout] trajectory : frame coordinate and box buffers updated while
  !!                 reading trajectories
  !! @param[inout] fitting : alignment settings, fitting atoms and working data
  !! @param[inout] option : runtime analysis settings and selected atom indices
  !! @param[inout] input : input file paths for topology, reference coordinates
  !!                 and models
  !! @param[inout] output : covariance and optional diagnostic output
  !!                 paths
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine analyze_tica_cartesian(molecule, trj_list, trajectory, fitting, option, &
                     input, output)

    ! formal arguments
    type(s_molecule),        intent(inout) :: molecule
    type(s_trj_list),        intent(inout) :: trj_list
    type(s_trajectory),      intent(inout) :: trajectory
    type(s_fitting),         intent(inout) :: fitting
    type(s_option),          intent(inout) :: option
    type(s_input),           intent(inout) :: input
    type(s_output),          intent(inout) :: output

    ! local variables
    type(s_pdb)              :: pdb_in
    type(s_trj_file)         :: trj_in
    integer                  :: natom, ntraj, nsela, nself, nvcv, nstru
    integer                  :: iatom, itraj, isel, istep
    integer                  :: i, j, alloc_stat

    real(wp), allocatable  :: mean_shift(:), feature_mean(:), lag_buffer(:,:,:)

    real(wp), allocatable  :: sqrt_mass (:)            ! root(mass)
    real(wp), allocatable  :: ave_coord (:,:)          ! Time averaged coordinate
    real(wp), allocatable  :: aft_coord (:,:)          !
    real(wp), allocatable  :: trj_coord (:,:)          ! trajectory of coordinate
    real(wp), allocatable  :: trj_lagged_coord (:,:)   ! trajectory of coordinate
    real(wp), allocatable  :: vcv_vector(:)            ! deviation from averaged coordinate
    real(wp), allocatable  :: vcv_lagged_vector(:)     ! deviation from averaged coordinate
    real(wp), allocatable  :: vcv_matrix(:,:)          ! Variance-Covariance matrix
    real(wp), allocatable  :: tica_matrix(:,:)         ! Variance-Covariance matrix with lag-time

    if (option%check_only) &
      return

    natom = molecule%num_atoms                  ! Number of atoms
    ntraj = size(trj_list%md_steps)             ! Number of md steps
    nsela = size(option%analysis_atom%idx)      ! Number of selected atoms
    nself = 0
    if (allocated(fitting%fitting_atom%idx)) nself = size(fitting%fitting_atom%idx)      ! Numbef of selected atoms for fitting
    if (option%vcv_matrix == VcvMatrixGlobal) then
      nvcv = nsela * 3                          ! Number of components of VCV matrix
    else
      if (nself == 0) call error_msg('Analyze> LOCAL analysis requires fitting atoms.')
      nvcv = nself * 3
    end if

    allocate(mean_shift(nvcv), feature_mean(nvcv))
    mean_shift = 0.0_wp
    allocate(lag_buffer(3,natom,option%time_lag+1))

    !---------------------------------
    ! allocate memory
    !---------------------------------

    allocate(sqrt_mass (natom),   &
             ave_coord (3,natom), &
             aft_coord (3,natom), &
             trj_coord (3,natom), &
             trj_lagged_coord (3,natom), &
             vcv_vector(nvcv),           &
             vcv_lagged_vector(nvcv),    &
             vcv_matrix(nvcv, nvcv),     &
             tica_matrix(nvcv, nvcv), stat=alloc_stat)

    if (alloc_stat /= 0) &
      call error_msg_alloc

    !---------------------------------
    ! setup mass
    !---------------------------------
    if (fitting%mass_weight) then
      call assign_mass(molecule)
    end if

    if (fitting%mass_weight) then
      do iatom = 1, natom
        sqrt_mass(iatom) = sqrt(molecule%mass(iatom))
      end do
    else
      do iatom = 1, natom
        sqrt_mass(iatom) = 1.0_wp
      end do
    end if

    !---------------------------------
    ! setup average coordintes
    !---------------------------------
    call input_pdb(input%pdb_avefile, pdb_in)

    if (nsela /= size(pdb_in%atom_name)) &
      call error_msg('Analyze> different count between pdb_avefile atom '// &
                     'and analysis_atom selection.')

    ! Mass weighted coordinate
    do isel = 1, nsela
      iatom = option%analysis_atom%idx(isel)
      ave_coord(1:3,iatom) = pdb_in%atom_coord(1:3,isel) * sqrt_mass(iatom)
    end do

    call dealloc_pdb_all(pdb_in)

    !----------------------------------
    ! setup reference coordinates for fitting
    !----------------------------------
    aft_coord = 0.0_wp
    if (nself > 0) then
      call input_pdb(input%pdb_aftfile, pdb_in)

      if (nself /= size(pdb_in%atom_name)) &
        call error_msg('Analyze> different count between pdb_aftfile atom '// &
                       'and fitting_atom selection.')

      ! Mass weighted coordinate
      do isel = 1, nself
        iatom = fitting%fitting_atom%idx(isel)
        aft_coord(1:3,iatom) = pdb_in%atom_coord(1:3,isel) * sqrt_mass(iatom)
      end do

      call dealloc_pdb_all(pdb_in)
    end if

    !----------------------------------
    ! setup vcv matrix
    !----------------------------------
    do i = 1, nvcv
      vcv_vector(i) = 0.0_wp
      do j = 1, nvcv
        vcv_matrix(i, j)  = 0.0_wp
        tica_matrix(i, j) = 0.0_wp
      end do
    end do

    !----------------------------------
    ! analysis loop Cartesian
    !----------------------------------
    nstru = 0
    do itraj = 1, ntraj
      if (trj_list%md_steps(itraj) <= option%time_lag) cycle

      call open_trj(trj_in, &
                    trj_list%filenames(itraj), &
                    trj_list%trj_format,       &
                    trj_list%trj_type, IOFileInput)

      do istep = 1, trj_list%md_steps(itraj)
        call read_trj(trj_in, trajectory)
        lag_buffer(:,:,mod(istep-1,option%time_lag+1)+1) = trajectory%coord
        if (istep <= option%time_lag) cycle
        trj_lagged_coord = lag_buffer(:,:,mod(istep-option%time_lag-1,option%time_lag+1)+1)

        if (mod(istep-option%time_lag-1, trj_list%ana_periods(itraj)) == 0) then

          nstru = nstru + 1
          write(MsgOut,*) '      number of structures = ', nstru

          !-----------------------------
          ! geometrical fitting
          !-----------------------------
          call run_fitting(fitting,             &
                           molecule%atom_coord, &
                           trajectory%coord,    &
                           trajectory%coord)
          call run_fitting(fitting,                 &
                           molecule%atom_coord,     &
                           trj_lagged_coord, &
                           trj_lagged_coord)

          !-----------------------------
          ! mass-weighted fitting
          !-----------------------------
          do iatom = 1, natom
            trj_coord(1:3,iatom) = trajectory%coord(1:3,iatom)*sqrt_mass(iatom)
          end do

          do iatom = 1, natom
            trj_lagged_coord(1:3,iatom) = trj_lagged_coord(1:3,iatom)*sqrt_mass(iatom)
          end do

          call run_fitting(fitting,   &
                           aft_coord, &
                           trj_coord, &
                           trj_coord)

          call run_fitting(fitting,   &
                           aft_coord, &
                           trj_lagged_coord, &
                           trj_lagged_coord)

          if (option%vcv_matrix == VcvMatrixGlobal) then

            call sum_tica_cartesian_covariance(option%analysis_atom%idx, &
                                trj_coord, &
                                trj_lagged_coord, &
                                ave_coord, &
                                vcv_vector, &
                                vcv_lagged_vector, &
                                vcv_matrix, &
                                tica_matrix, mean_shift)
          else

            call sum_tica_cartesian_covariance(fitting%fitting_atom%idx, &
                                trj_coord, &
                                trj_lagged_coord, &
                                aft_coord, &
                                vcv_vector, &
                                vcv_lagged_vector, &
                                vcv_matrix, &
                                tica_matrix, mean_shift)
          end if

        end if

      end do

      call close_trj(trj_in)

    end do

    !-------------------------------------------
    ! make the varience-covarience matrix
    !-------------------------------------------
    ! Subtract the shared endpoint mean from both covariance estimates.
    if (nstru <= 0) call error_msg('Analyze> no valid lagged pairs.')
    mean_shift = mean_shift/real(nstru,wp)
    do i = 1, nvcv
      do j = 1, nvcv
        vcv_matrix(i,j) = vcv_matrix(i,j)/real(nstru,wp)-mean_shift(i)*mean_shift(j)
        tica_matrix(i,j) = tica_matrix(i,j)/real(nstru,wp)-mean_shift(i)*mean_shift(j)
      end do
    end do
    do isel = 1, nvcv/3
      if (option%vcv_matrix == VcvMatrixGlobal) then
        iatom = option%analysis_atom%idx(isel)
        feature_mean(3*isel-2:3*isel) = ave_coord(:,iatom)
      else
        iatom = fitting%fitting_atom%idx(isel)
        feature_mean(3*isel-2:3*isel) = aft_coord(:,iatom)
      end if
    end do
    feature_mean = feature_mean + mean_shift
    call write_feature_mean(option%meanfile, feature_mean)

    !------------------------------------------------------
    ! output RMS deviation and Varience-covarience matrix
    !------------------------------------------------------
    write(MsgOut,*) 'INFO> output RMSF and VCV Matrix'
    write(MsgOut,*) ' '

    if (option%vcv_matrix == VcvMatrixGlobal) then

      call output_tica_cartesian(output, option%ticafile, &
                          molecule, &
                          option%analysis_atom%idx, &
                          sqrt_mass,      &
                          vcv_matrix,     &
                          tica_matrix )

    else

      call output_tica_cartesian(output, option%ticafile, &
                          molecule, &
                          fitting%fitting_atom%idx, &
                          sqrt_mass,      &
                          vcv_matrix,     &
                          tica_matrix )

    end if


    !------------------------------------------------------
    ! Output summary
    !------------------------------------------------------
    write(MsgOut,'(A)') 'Analyze> Detailed information in the output files'
    write(MsgOut,'(A)') ''
    write(MsgOut,'(A)') '  [rmsfile] ' // trim(output%rmsfile)
    write(MsgOut,'(A)') '    Column 1: Index of the analysis atom'
    write(MsgOut,'(A)') '    Column 2: Residue number of the analysis atom'
    write(MsgOut,'(A)') '    Column 3: Atom name of the analysis atom'
    write(MsgOut,'(A)') '    Column 4: Root-mean-square fluctuation (RMSF)(angstrom)'
    write(MsgOut,'(A)') '    Column 5: B-factor ([(8*PI^2)/3]*(RMSF)^2)'
    write(MsgOut,'(A)') ''


    !------------------------------------------------------
    ! deallocate memory
    !------------------------------------------------------
    deallocate(vcv_matrix, vcv_vector, vcv_lagged_vector, tica_matrix,&
               trj_coord, trj_lagged_coord, aft_coord, ave_coord, sqrt_mass, mean_shift, feature_mean, lag_buffer)

    return

  end subroutine analyze_tica_cartesian

end module fa_analyze_mod
