#/bin/bash

if [ $# -ne 3 ]; then
  echo "Usage: ./demo.sh d maxn nap # with d>0 squarefree, e.g.  ./demo.sh 17 10 25"
  exit
fi

make all

# Define parameters for the demo run

d=$1           # square-free positive integer for the field Q(sqrt(-d))
verb=0       # verbosity of output
nmax=$2   # bound on level norm
nap=$3      # number of a_P to be computed for each newform

field="Q(sqrt(-"$d"))"
echo "Field:                    "${field}
echo "Max level norm: "${nmax}
echo "Number of aP:    "${nap}
echo

# Create directories for data files and output files

export NF_DIR=nf_demo
mkdir -p ${NF_DIR}
export NS_DIR=ns_demo
mkdir -p ${NS_DIR}
export GEODATA_DIR=geodata_demo
mkdir -p ${GEODATA_DIR}
export OUTPUT=demo_output
mkdir -p ${OUTPUT}

# Set names for output files depending on (d,nmax,nap)

outfile=${OUTPUT}"/"${d}"_"${nmax}"_"${nap}"_output.txt"
outfile2=${OUTPUT}"/full_data_"${d}"_"${nmax}"_"${nap}".txt"
outfile3=${OUTPUT}"/concise_data_"${d}"_"${nmax}"_"${nap}".txt"

# The geometric data would be created automatically by the main
# program to find newspaces and newforms, but we create it in advance
# so that the output is kept separate.

echo "Running make_geodata on field "${field}" (if necessary)"
echo 0 $d | ./make_geodata
echo

# Run the main program to find newspaces and newforms:

echo "Running make_nsp_loop on field "${field}" to level norm "${nmax}" with "${nap}" ap"
echo "Output will be in "${outfile}
time echo $d ${verb} ${nap} 1 ${nmax} | ./make_nsp_loop > ${outfile}
echo

# Show two different display formats for the stored data.  The concise form will used for uploading to the LMFDB.

echo "done.  Rereading from stored data files, detailed output in "${outfile2}
echo $d 1 ${nmax} | ./display_nsp_loop > ${outfile2}
echo
echo "done.  Rereading from stored data files, concise output in "${outfile3}
echo $d 1 ${nmax} | ./list_nsp_loop > ${outfile3}
echo
echo "done."



