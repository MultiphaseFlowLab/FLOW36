module purge
module load gcc/11.3.0

make clean
make
mkdir -p output
./area
