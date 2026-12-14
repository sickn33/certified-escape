set -eu
if [ -d /opt/homebrew/opt/mpfr ];then
 export CPLUS_INCLUDE_PATH=/opt/homebrew/opt/mpfr/include:/opt/homebrew/opt/gmp/include
 export LIBRARY_PATH=/opt/homebrew/opt/mpfr/lib:/opt/homebrew/opt/gmp/lib
fi
c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off "$1.cpp" -lmpfr -lgmp -o "$1"
