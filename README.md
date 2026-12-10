bianchi-progs
=============

Programs for computing Bianchi modular forms (over general imaginary quadratic fields), including an implementation of Swan's algorithm.

- code/ contains current C++ code

- Swan/ contains a Sage implementation of Swan's algorithm, now
  obsolete except for being able to draw 2D and 3D pictures of
  fundamental domains; for example, see the Jupyter notebooks Q17,
  Q31, Q163 etc.

- a68/ contains my Algol68 code from 1978-1990 including Whitley's code from her 1990 thesis, now obsolete
- Bygott/ contains Bygott's C++ code from his 1999 Exeter thesis, now obsolete
- Lingham/ contains Lingham's magma code from his 2005 thesis, now obsolete
- Aranes/ contains Maite Aranes's Sage code from her 2010 thesis, now obsolete
- magma/ contains some magma files including cached data for 4 class number 1 fields

To build the C++ code, which has eclib v20261102 as prerequisite (which in turn required PARI, NTL and FLINT):

- cd into the code directory
- run 'make all' (or 'make -j all' for a parallel build)
- (optional) run 'make check' (or 'make -j check' for parallel checking of several fields in parallel)

To run the code normally: create directories code/newforms and
code/newspaces, or make these links to separate data directories.
These directory names are used by the relevant programs unless
overridden by the values of the environment variables NF_DIR and
NSP_DIR (as is done by the make check and demo scripts).

For a demo of the code to compute all newspaces and d-dimensional
newforms, use the script demo.sh in code/.  This runs 'make all' to
make sure that the code has been built, so you can edit that to 'make
-j all' or similar if appropriate.

- run './demo.sh d maxn nap' # with d>0 squarefree

For example, to reproduce the data in John Cremona's 1981 PhD thesis in under 10s:

- ./demo.sh 1 500 25
- ./demo.sh 2 300 25
- ./demo.sh 3 500 25
- ./demo.sh 7 200 25
- ./demo.sh 11 200 25

and to reproduce the data in over Q(sqrt(-17)) in "Bianchi modular
forms over imaginary quadratic fields with an arbitrary class group"
by John Cremona, Kalani Thalagoda, and Dan Yasaki (Arxiv 2502.000141)
in about 18 minutes:

./demo.sh 17 200 25
