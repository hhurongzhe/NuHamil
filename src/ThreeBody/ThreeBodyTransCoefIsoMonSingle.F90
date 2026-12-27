module ThreeBodyTransCoefIsoMonSingle
  use omp_lib
  use ClassSys
  use LinAlgLib
  use StoreCouplings
  use SingleParticleState
  use ThreeBodyJacobiSpace
  use ThreeBodyLabSpaceIsoMon
  use ThreeBodyTransCoefIsospinSingle
  use ThreeBodyTransformBlocks, only: radial_column, matrix32, contract_pair, ShellWorkspace, group_lab_rows, shell_offsets
  implicit none
#define single_precision
#define PRECISION Single
#include "ThreeBodyTransCoefIsoMon.inc"
#undef PRECISION
#undef single_precision
end module ThreeBodyTransCoefIsoMonSingle
