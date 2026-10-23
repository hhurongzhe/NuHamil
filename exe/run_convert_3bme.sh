#!/bin/sh
set -e

exe="/Users/mac/Nuclear/Codes/NuHamil-public-main/exe/NuHamil.exe"

cat > Input_convert_no2b.dat <<EOF
&input
  rank = 3
  file_convert = .true.
  only_no2b_elements = .true.
  hw = 16
  emax = 14
  lmax = 14
  e2max = 28
  e3max = 24
  file_name_3n_original = "ThBME_NO2B_EM7.5_hw16_emax14_e2max28_e3max24.me3j.gz"
  file_name_3n_converted = "ThBME_NO2B_EM7.5_hw16_emax14_e2max28_e3max24.stream.bin"
&end
EOF

"$exe" Input_convert_no2b.dat
rm Input_convert_no2b.dat
