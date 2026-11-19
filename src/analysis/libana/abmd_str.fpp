!--------1---------2---------3---------4---------5---------6---------7---------8
!
!  Module   abmd_str_mod
!> @brief   structure of abmd information
!! @authors Shingo Ito (SI)
!
!  (c) Copyright 2014 RIKEN. All rights reserved.
!
!--------1---------2---------3---------4---------5---------6---------7---------8

#ifdef HAVE_CONFIG_H
#include "../../config.h"
#endif

module abmd_str_mod

  use string_mod
  use messages_mod
  use constants_mod

  implicit none
  private

  ! bias potential and reaction coordinate
  type, public :: s_abmd
    integer                             :: num_replica     ! # of replicas
    integer                             :: ndata           ! dim1 * dim2 * ... dimn
    integer                             :: total_grid      ! # of step (MD stap / freq of monitor)
    integer,            allocatable     :: nxi(:)          ! # of reaction coordinate, nrep
    integer,            allocatable     :: ngrid(:)        ! nxi
    character(MaxLine), allocatable     :: bias_pot(:,:,:) ! nrep, nstep, ndata
    character(MaxLine), allocatable     :: reac_coord(:,:) ! nrep, nstep
  end type s_abmd


  ! subroutines
  public  :: alloc_abmd
  public  :: dealloc_abmd

contains

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    alloc_abmd
  !> @brief        allocate abmd parameters
  !! @authors      SI
  !! @param[inout] abmd : abmd parameters information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8
  
  subroutine alloc_abmd(abmd)

    ! formal argments
    type(s_abmd),            intent(inout) :: abmd

    ! local variables
    integer                 :: alloc_stat, dealloc_stat


    alloc_stat   = 0
    dealloc_stat = 0

    allocate(abmd%nxi       (abmd%num_replica), &
             abmd%bias_pot  (abmd%num_replica, abmd%total_grid, abmd%ndata), &
             abmd%reac_coord(abmd%num_replica, abmd%total_grid), &
             stat = alloc_stat)

    abmd%ngrid(:) = 0 

    return

  end subroutine alloc_abmd

  !======1=========2=========3=========4=========5=========6=========7=========8
  !
  !  Subroutine    dealloc_abmd
  !> @brief        deallocate abmd parameters
  !! @authors      SI
  !! @param[inout] abmd : abmd parameters information
  !
  !======1=========2=========3=========4=========5=========6=========7=========8
  
  subroutine dealloc_abmd(abmd)

    ! formal argments
    type(s_abmd),            intent(inout) :: abmd

    ! local variables
    integer                  :: dealloc_stat


    dealloc_stat = 0

    if (allocated(abmd%nxi)) then
      deallocate(abmd%nxi,        &
                 abmd%ngrid,      &
                 abmd%bias_pot,   &
                 abmd%reac_coord, &
                 stat = dealloc_stat)
    end if

    if (dealloc_stat /= 0) call error_msg_dealloc

    return

  end subroutine dealloc_abmd

end module abmd_str_mod
