!===============================================================================
! Module      : module_precision
! Description : Définition normalisée des types flottants et entiers conformes
!               à ISO_FORTRAN_ENV (Fortran 2018) et IEEE 754 pour COVOF-3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018
!===============================================================================
module module_precision
  use, intrinsic :: iso_fortran_env, only: real64, real32, int32, int64
  implicit none
  private

  integer, parameter, public :: dp = real64
  integer, parameter, public :: sp = real32
  integer, parameter, public :: i4 = int32
  integer, parameter, public :: i8 = int64
  integer, parameter, public :: ip = i4

end module module_precision
