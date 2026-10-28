!--------1---------2---------3---------4---------5---------6---------7---------8
!
!  Module   ea_option_mod
!> @brief   module for analysis options
!! @authors Norio Takase (NT), Tomoaki Yagi (TY)
!
!  (c) Copyright 2014 RIKEN. All rights reserved.
!
!--------1---------2---------3---------4---------5---------6---------7---------8

#ifdef HAVE_CONFIG_H
#include "../../../config.h"
#endif

module ea_option_mod

  use fileio_control_mod
  use string_mod, only: MaxFilename
  use messages_mod

  implicit none
  private

  ! structures
  type, public :: s_opt_info

    character(MaxFilename) :: ticafile = ''
    character(len=:), allocatable :: mode

  end type s_opt_info

  ! structures
  type, public :: s_option

    character(MaxFilename) :: ticafile = ''
    character(len=:), allocatable :: mode

  end type s_option

  ! subroutines
  public  :: show_ctrl_option
  public  :: read_ctrl_option
  public  :: setup_option

contains

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    show_ctrl_option
  !> @brief        show control parameters in OPTION section
  !! @authors      NT, TY
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine show_ctrl_option

    write(MsgOut,'(A)') '[OPTION]'
    write(MsgOut,'(A)') 'MODE           = PCA              # analysis mode (PCA or TICA)'
    write(MsgOut,'(A)') ' '

    return

  end subroutine show_ctrl_option

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    read_ctrl_option
  !> @brief        read control parameters in OPTION section
  !! @authors      NT, TY
  !! @param[in]    handle   : unit number of control file
  !! @param[inout] opt_info : OPTION section control parameters information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine read_ctrl_option(handle, opt_info)

    ! parameters
    character(*),            parameter     :: Section = 'Option'

    ! formal arguments
    integer,                 intent(in)    :: handle
    type(s_opt_info),        intent(inout) :: opt_info

    allocate(character(len=5) :: opt_info%mode)
    opt_info%mode(:) = 'PCA'

    !-------------------------------------------------------------
    ! read parameters
    !-------------------------------------------------------------

    call begin_ctrlfile_section(handle, Section)

    call read_ctrlfile_string(handle, Section, 'mode', &
                               opt_info%mode)


    call end_ctrlfile_section (handle)


    !-------------------------------------------------------------
    ! write parameters to MsgOut
    !-------------------------------------------------------------
    write(MsgOut,'(A)') 'Read_Ctrl_Option> Parameters of Options'
    write(MsgOut,'(A20,A10)') &
                    '  analysis mode   = ',  opt_info%mode

    write(MsgOut,'(A)') ''

    return

  end subroutine read_ctrl_option

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    setup_option
  !> @brief        setup option information
  !! @authors      NT, TY
  !! @param[in]    opt_info : OPTION section control parameters information
  !! @param[inout] option   : option information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8

  subroutine setup_option(opt_info, option)

    ! formal arguments
    type(s_opt_info),        intent(in)    :: opt_info
    type(s_option),          intent(inout) :: option

    ! Copy the analysis mode and time-lagged covariance input path.
    option%mode = opt_info%mode
    option%ticafile = opt_info%ticafile

    return

  end subroutine setup_option

end module ea_option_mod
