!--------1---------2---------3---------4---------5---------6---------7---------8
!
!  Module   pa_analyze_mod
!> @brief   run analyzing trajectories
!! @authors Norio Takase (NT), Tomoaki Yagi (TY)
!
!  (c) Copyright 2014 RIKEN. All rights reserved.
!
!--------1---------2---------3---------4---------5---------6---------7---------8

#ifdef HAVE_CONFIG_H
#include "../../../config.h"
#endif

module pa_analyze_mod

  use pa_option_str_mod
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
  private :: read_feature_mean
  private :: check_model_modes
  private :: assign_mass
  private :: sum_project
  private :: out_project

contains

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze
  !> @brief        dispatch trajectory projection by analysis mode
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
        call error_msg('Analyze> dihedral projection requires mode=TICA.')
      if (len_trim(option%meanfile) > 0) &
        call error_msg('Analyze> meanfile requires explicit mode=TICA.')
      call analyze_pca(molecule, trj_list, trajectory, fitting, option, &
                       input, output)
    case ('TICA')
      if (option%check_only) return
      if (len_trim(option%meanfile) == 0) &
        call error_msg('Analyze> INPUT meanfile is required for mode=TICA.')
      if (len_trim(input%valfile) == 0 .or. &
          len_trim(input%vecfile) == 0) &
        call error_msg('Analyze> INPUT valfile and vecfile are required.')
      if (len_trim(output%prjfile) == 0) &
        call error_msg('Analyze> OUTPUT prjfile is required.')
      select case (option%coordinate)
      case ('cartesian')
        call analyze_tica_cartesian(molecule, trj_list, trajectory, fitting, &
                                     option, input, output)
      case ('dihedral')
        call analyze_tica_dihedral(trj_list, trajectory, option, input, output)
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
    real(wp)                 :: nstru_r, ttl_mass, rmsf
    integer                  :: natom, ntraj, nsela, nself, nstru
    integer                  :: iatom, itraj, isel, istep, nvcv
    integer                  :: val_in, vec_in, prj_out
    integer                  :: i, j, alloc_stat

    real(wp),   allocatable  :: sqrt_mass (:)
    real(wp),   allocatable  :: ave_coord (:,:)
    real(wp),   allocatable  :: aft_coord (:,:)
    real(wp),   allocatable  :: trj_coord (:,:)
    real(wp),   allocatable  :: eig_value (:)
    real(wp),   allocatable  :: eig_vector(:,:)
    real(wp),   allocatable  :: vector(:)
    real(wp),   allocatable  :: project(:)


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
    allocate(sqrt_mass (natom),      &
             ave_coord (3,natom),    &
             aft_coord (3,natom),    &
             trj_coord (3,natom),    &
             eig_value (nvcv),       &
             eig_vector(nvcv, nvcv), &
             vector    (nvcv),       &
             project   (option%num_pca), stat=alloc_stat)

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
    call input_pdb(input%pdb_aftfile, pdb_in)

    if (nself /= size(pdb_in%atom_name)) &
      call error_msg('Analyze> different count between pdb_aftfile atom '// &
                     'and fitting_atom selection.')

    do isel = 1, nself
      iatom = fitting%fitting_atom%idx(isel)
      aft_coord(1:3,iatom) = pdb_in%atom_coord(1:3,isel) * sqrt_mass(iatom)
    end do

    call dealloc_pdb_all(pdb_in)

    ! setup eigen-vector and eigen-val
    call open_file(val_in, input%valfile, IOFileInput)
    call open_file(vec_in, input%vecfile, IOFileInput)

    do i = 1, nvcv
      read(val_in,*,err=900,end=900) eig_value(i)
      do j = 1, nvcv
        read(vec_in,*,err=900,end=900) eig_vector(j,i)
      end do
    end do

    call close_file(val_in)
    call close_file(vec_in)

    ! setup total mass
    if (fitting%mass_weight) then
      ttl_mass = 0.0_wp
      do  isel = 1, nsela
        iatom = option%analysis_atom%idx(isel)
        ttl_mass = ttl_mass + molecule%mass(iatom)
      end do
    else
      ttl_mass = 1.0_wp
    end if

    ! setup project
    do i = 1, option%num_pca
      project(i) = 0.0_wp
    end do


    ! compute rmsf
    !
    write(MsgOut,'(A)') 'Analyze> rmsf (A)'

    do i = 1, option%num_pca
      rmsf = sqrt(eig_value(i) / ttl_mass)
      write(MsgOut,*) i, rmsf
    end do
    write(MsgOut,*)    ' '


    ! open output file
    !
    call open_file(prj_out, output%prjfile, IOFileOutputNew)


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

            call sum_project(option%analysis_atom%idx, &
                             option%num_pca, ttl_mass, &
                             trj_coord, ave_coord,     &
                             eig_vector, vector, project)
          else

            call sum_project(fitting%fitting_atom%idx, &
                             option%num_pca, ttl_mass, &
                             trj_coord, aft_coord,     &
                             eig_vector, vector, project)
          end if

          call out_project(prj_out, option%num_pca, nstru, &
                             project)

        end if

      end do

      call close_trj(trj_in)

    end do


    ! close output file
    !
    call close_file(prj_out)

    ! Output summary
    !
    write(MsgOut,'(A)') ''
    write(MsgOut,'(A)') 'Analyze> Detailed information in the output files'
    write(MsgOut,'(A)') ''
    write(MsgOut,'(A)') '  [prjfile] ' // trim(output%prjfile)
    write(MsgOut,'(A)') '    Column 1: Snapshot index'
    write(MsgOut,'(A)') '    Column 2: Projected coordinates on the PC1 axis'
    write(MsgOut,'(A)') '       :                    :'
    write(MsgOut,'(A)') '    Column N: Projected coordinates on the PC(N-1) axis'
    write(MsgOut,'(A)') ''

    ! deallocate memory
    !
    deallocate(project, vector, eig_vector, eig_value, &
               trj_coord, aft_coord, ave_coord, sqrt_mass)

    return

900 call error_msg('Analyze> mismatch VEC/ VAL file from atom selection count')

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
  !  Subroutine    sum_project
  !> @brief        sum project
  !! @authors      NT
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine sum_project(idx, num_pca, ttl_mass, trj_coord, ave_coord, &
                         eig_vector, vector, project)

    ! formal arguments
    integer,                 intent(in)    :: idx(:)
    integer,                 intent(in)    :: num_pca
    real(wp),                intent(in)    :: ttl_mass
    real(wp),                intent(in)    :: trj_coord(:,:)
    real(wp),                intent(in)    :: ave_coord(:,:)
    real(wp),                intent(in)    :: eig_vector(:,:)
    real(wp),                intent(inout) :: vector(:)
    real(wp),                intent(inout) :: project(:)

    ! local variables
    integer                  :: i, j, k, iatom, nsel, nvcv


    nsel = size(idx)
    nvcv  = nsel * 3

    do i = 1, nsel
      iatom = idx(i)
      vector(3*(i-1)+1) = trj_coord(1,iatom) - ave_coord(1,iatom)
      vector(3*(i-1)+2) = trj_coord(2,iatom) - ave_coord(2,iatom)
      vector(3*(i-1)+3) = trj_coord(3,iatom) - ave_coord(3,iatom)
    end do

    do i = 1, num_pca
      project(i) = 0.0_wp
      ! j = nvcv - i + 1
      do k = 1, nvcv
        project(i) = project(i) + vector(k) * eig_vector(k,i)
      end do
      project(i) = project(i) / sqrt(ttl_mass)
    end do

    return

  end subroutine sum_project

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    out_project
  !> @brief        out project
  !! @authors      NT
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine out_project(prj_out, num_pca, nstru, project)

    ! formal arguments
    integer,                 intent(in)    :: prj_out
    integer,                 intent(in)    :: num_pca
    integer,                 intent(in)    :: nstru
    real(wp),                intent(in)    :: project(:)
    
    ! local variables
    integer                  :: i


    write(prj_out, '(i9,100(f10.5,1x))') nstru, (project(i),i=1,num_pca)
    write(MsgOut,  '(i9,100(f10.5,1x))') nstru, (project(i),i=1,num_pca)

    return

  end subroutine out_project

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    read_feature_mean
  !> @brief        read the training mean and check its feature dimension
  !! @authors      TY
  !! @param[in] filename : explicit INPUT meanfile path
  !! @param[out] mean : training mean; array size sets the expected feature
  !!                 dimension
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine read_feature_mean(filename, mean)

    character(*), intent(in)  :: filename
    real(wp),     intent(out) :: mean(:)

    integer                  :: unit, n, ios


    if (len_trim(filename) == 0) &
      call error_msg('Read_Mean> INPUT meanfile is required for mode=TICA.')
    call open_file(unit, filename, IOFileInput)
    read(unit, *, iostat=ios) n
    if (ios /= 0) call error_msg('Read_Mean> Invalid meanfile header.')
    if (n /= size(mean)) &
      call error_msg('Read_Mean> meanfile feature dimension mismatch.')
    read(unit, *, iostat=ios) mean
    if (ios /= 0) call error_msg('Read_Mean> Invalid meanfile values.')
    call close_file(unit)
    write(MsgOut, '(A,A)') 'Read_Mean> Training mean: ', trim(filename)

    return

  end subroutine read_feature_mean

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    check_model_modes
  !> @brief        validate feature dimension and requested retained modes
  !! @authors      TY
  !! @param[in] valfile : eigenvalue file path used to determine the available
  !!                 mode count
  !! @param[in] vecfile : eigenvector file path with one component per record
  !! @param[in] nfeature : expected number of input features per eigenvector
  !! @param[in] requested : number of projection modes requested by num_pca
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine check_model_modes(valfile, vecfile, nfeature, requested)

    character(*), intent(in) :: valfile, vecfile
    integer,      intent(in) :: nfeature, requested

    integer                 :: unit, ios, nmodes, nvalues
    real(wp)                :: value
    character(128)          :: message


    nmodes = 0
    call open_file(unit, valfile, IOFileInput)
    do
      read(unit, *, iostat=ios) value
      if (ios < 0) exit
      if (ios > 0) call error_msg('Check_Model> Invalid valfile.')
      nmodes = nmodes+1
    end do
    call close_file(unit)
    if (requested < 1 .or. requested > nmodes) then
      write(message, '(A,I0,A,I0,A)') &
        'Check_Model> num_pca=', requested, '; available modes=', nmodes, '.'
      call error_msg(trim(message))
    end if
    nvalues = 0
    call open_file(unit, vecfile, IOFileInput)
    do
      read(unit, *, iostat=ios) value
      if (ios < 0) exit
      if (ios > 0) call error_msg('Check_Model> Invalid vecfile.')
      nvalues = nvalues+1
    end do
    call close_file(unit)
    if (nvalues /= nfeature*nmodes) &
      call error_msg('Check_Model> vecfile size differs from features*modes.')
    write(MsgOut, '(A,I0,A,I0)') &
      'Check_Model> Features=', nfeature, '; available modes=', nmodes

    return

  end subroutine check_model_modes

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze_tica_dihedral
  !> @brief        project centered torsion features onto TICA modes
  !! @authors      TY
  !! @param[inout] trj_list : trajectory paths, frame counts and frame-sampling
  !!                 periods
  !! @param[inout] trajectory : frame coordinate and box buffers updated while
  !!                 reading trajectories
  !! @param[inout] option : runtime analysis settings and selected atom indices
  !! @param[inout] input : model, topology and reference-coordinate input paths
  !! @param[inout] output : projection output file path
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine analyze_tica_dihedral(trj_list, trajectory, option, input, output)
    type(s_trj_list), intent(inout) :: trj_list
    type(s_trajectory), intent(inout) :: trajectory
    type(s_option), intent(inout) :: option
    type(s_input), intent(inout) :: input
    type(s_output), intent(inout) :: output
    type(s_trj_file) :: trj_in
    integer :: nsela, n, i, j, itraj, istep, count, vec_in, prj_out
    real(wp) :: angle
    real(wp), allocatable :: mean(:), x(:), vectors(:,:), project(:)

    nsela = size(option%analysis_atom%idx)
    if (nsela < 4) call error_msg('Analyze> dihedral projection requires at least four atoms.')
    if (option%vcv_matrix /= VcvMatrixGlobal) &
      call error_msg('Analyze> dihedral projection requires vcv_matrix=GLOBAL.')
    n = (nsela-3)*2
    if (any(trj_list%ana_periods <= 0)) call error_msg('Analyze> ana_period must be positive.')
    call check_model_modes(input%valfile, input%vecfile, &
                           n, option%num_pca)
    allocate(mean(n), x(n), &
             vectors(n,option%num_pca), project(option%num_pca))
    call read_feature_mean(option%meanfile, mean)
    call open_file(vec_in, input%vecfile, IOFileInput)
    do i = 1, option%num_pca
      do j = 1, n
        read(vec_in,*,err=900,end=900) vectors(j,i)
      end do
    end do
    call close_file(vec_in)
    call open_file(prj_out, output%prjfile, IOFileOutputNew)
    count = 0
    do itraj = 1, size(trj_list%md_steps)
      call open_trj(trj_in, trj_list%filenames(itraj), trj_list%trj_format, trj_list%trj_type, IOFileInput)
      do istep = 1, trj_list%md_steps(itraj)
        call read_trj(trj_in, trajectory)
        if (mod(istep-1,trj_list%ana_periods(itraj)) /= 0) cycle
        do i = 1, nsela-3
          angle = compute_dih(trajectory%coord(:,option%analysis_atom%idx(i)), &
                              trajectory%coord(:,option%analysis_atom%idx(i+1)), &
                              trajectory%coord(:,option%analysis_atom%idx(i+2)), &
                              trajectory%coord(:,option%analysis_atom%idx(i+3))) * PI/180.0_wp
          x(2*i-1) = cos(angle)
          x(2*i) = sin(angle)
        end do
        project = matmul(transpose(vectors), x-mean)
        count = count + 1
        write(prj_out, '(i9,100(f15.5,1x))') count, (project(i),i=1,option%num_pca)
        write(MsgOut,  '(i9,100(f15.5,1x))') count, (project(i),i=1,option%num_pca)
      end do
      call close_trj(trj_in)
    end do
    call close_file(prj_out)
    deallocate(mean, x, vectors, project)
    return
900 call error_msg('Analyze> requested more modes than available in VEC/VAL files.')
  end subroutine analyze_tica_dihedral

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    analyze_tica_cartesian
  !> @brief        project fitted Cartesian features onto TICA modes
  !! @authors      NT, TY
  !! @param[inout] molecule : molecular topology, reference coordinates and masses
  !! @param[inout] trj_list : trajectory paths, frame counts and sampling periods
  !! @param[inout] trajectory : coordinate buffers updated while reading frames
  !! @param[inout] fitting : alignment settings, fitting atoms and working data
  !! @param[inout] option : selected atoms, mean path and requested mode count
  !! @param[inout] input : eigenvector, eigenvalue and fitting-reference paths
  !! @param[inout] output : projection output path
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine analyze_tica_cartesian(molecule, trj_list, trajectory, fitting, &
                                    option, input, output)

    ! formal arguments
    type(s_molecule),   intent(inout) :: molecule
    type(s_trj_list),   intent(inout) :: trj_list
    type(s_trajectory), intent(inout) :: trajectory
    type(s_fitting),    intent(inout) :: fitting
    type(s_option),     intent(inout) :: option
    type(s_input),      intent(inout) :: input
    type(s_output),     intent(inout) :: output

    ! local variables
    type(s_pdb) :: pdb_in
    type(s_trj_file) :: trj_in
    integer :: natom, nself, n, i, j, iatom, itraj, istep, count
    integer :: vec_in, prj_out, alloc_stat
    integer, allocatable :: idx(:)
    real(wp), allocatable :: sqrt_mass(:), aft_coord(:,:), trj_coord(:,:)
    real(wp), allocatable :: mean(:), x(:), vectors(:,:), project(:)

    if (any(trj_list%ana_periods <= 0)) &
      call error_msg('Analyze> ana_period must be positive.')
    natom = molecule%num_atoms
    nself = 0
    if (allocated(fitting%fitting_atom%idx)) nself = size(fitting%fitting_atom%idx)
    if (option%vcv_matrix == VcvMatrixGlobal) then
      idx = option%analysis_atom%idx
    else
      if (nself == 0) call error_msg('Analyze> LOCAL analysis requires fitting atoms.')
      idx = fitting%fitting_atom%idx
    end if
    n = 3*size(idx)
    call check_model_modes(input%valfile, input%vecfile, n, option%num_pca)
    allocate(sqrt_mass(natom), aft_coord(3,natom), trj_coord(3,natom), &
             mean(n), x(n), vectors(n,option%num_pca), &
             project(option%num_pca), stat=alloc_stat)
    if (alloc_stat /= 0) call error_msg_alloc

    ! Apply the same atom masses used to construct the training features.
    if (fitting%mass_weight) then
      call assign_mass(molecule)
      sqrt_mass = sqrt(molecule%mass)
    else
      sqrt_mass = 1.0_wp
    end if

    ! The second fitting reference uses the same mass weighting as the frames.
    aft_coord = 0.0_wp
    if (nself > 0) then
      call input_pdb(input%pdb_aftfile, pdb_in)
      if (nself /= size(pdb_in%atom_name)) &
        call error_msg('Analyze> different count between pdb_aftfile atom '// &
                       'and fitting_atom selection.')
      do i = 1, nself
        iatom = fitting%fitting_atom%idx(i)
        aft_coord(:,iatom) = pdb_in%atom_coord(:,i)*sqrt_mass(iatom)
      end do
      call dealloc_pdb_all(pdb_in)
    end if

    call read_feature_mean(option%meanfile, mean)
    call open_file(vec_in, input%vecfile, IOFileInput)
    do i = 1, option%num_pca
      do j = 1, n
        read(vec_in,*,err=900,end=900) vectors(j,i)
      end do
    end do
    call close_file(vec_in)
    call open_file(prj_out, output%prjfile, IOFileOutputNew)

    count = 0
    do itraj = 1, size(trj_list%md_steps)
      call open_trj(trj_in, trj_list%filenames(itraj), &
                    trj_list%trj_format, trj_list%trj_type, IOFileInput)
      do istep = 1, trj_list%md_steps(itraj)
        call read_trj(trj_in, trajectory)
        if (mod(istep-1,trj_list%ana_periods(itraj)) /= 0) cycle
        call run_fitting(fitting, molecule%atom_coord, &
                         trajectory%coord, trajectory%coord)
        do iatom = 1, natom
          trj_coord(:,iatom) = trajectory%coord(:,iatom)*sqrt_mass(iatom)
        end do
        call run_fitting(fitting, aft_coord, trj_coord, trj_coord)
        do i = 1, size(idx)
          x(3*i-2:3*i) = trj_coord(:,idx(i))
        end do
        project = matmul(transpose(vectors), x-mean)
        count = count + 1
        write(prj_out, '(i9,100(f15.5,1x))') count, (project(i),i=1,option%num_pca)
        write(MsgOut,  '(i9,100(f15.5,1x))') count, (project(i),i=1,option%num_pca)
      end do
      call close_trj(trj_in)
    end do
    call close_file(prj_out)
    deallocate(idx, sqrt_mass, aft_coord, trj_coord, mean, x, vectors, project)
    return
900 call error_msg('Analyze> mismatch VEC/ VAL file from atom selection count')

  end subroutine analyze_tica_cartesian

end module pa_analyze_mod
