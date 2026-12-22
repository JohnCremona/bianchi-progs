# List of all programs in binachi-progs/code

## Programs to test the quadratic field classes

- fieldinfo
   -  Display basic field info: class group and primes

- tquads
   -  Test the Quad class

- tratquad
   -  Test the RatQuad class

- qidl_labels
   -  Output a list of labels of ideals in a range of norms

- looptest, qidltest
   -  Test looper classes for integral elements and ideals

- P1Ntest
   -   Test the P1N class

## Programs for Swan algorithm and tessellations

- swan_test
   -  Test program for conversion to using SwanData class
- swan_hom_test
   -  Read or compute Swan data and display integral homology

- make_geodata
   -  Create a geodata file for a field if it does not
      already exist, using Swan's algorithm + tessellation code

## Programs to test homology computation and Hecke operators

- hecketest, hecketest_modp
   -   Simple test for Hecke operators
- newhecke, newhecke_modp
   -  Hecke operators: factored characteristic polynomials on the new cuspidal subspace

- dimtable, dimtable_modp
   -  Table of GL2/SL2 homology and cuspidal homology dimensions

- homtest
   -  Test for homspace class

- int_hom
   -  Compute GL2 and SL2 integral homology (assuming that a geodata file exists).
      Outputs a gp script in gp subdirectory or actually computes it

## Programs to compute and display 1D newforms

- compare_dim1_nf, compare_dim1_nf_loop
   -  Read and compare precomputed (1-dimensional) newforms in newforms/ and newspaces/

- modularity, modularity_modp
   -  Check individual ap against input values for given level(s)

- nftest
   -  Read and display precomputed 1D newforms data

- moreap, moreap1
   -  Compute more ap for given level(s) for 1D newforms (many or single P versions)

- makenf, makenf_modp, makenf_loop
   -  Compute 1D newforms

- nflist, nflist_loop
   -  Concise list of precomputed 1D newforms

## Programs to compute / display dimension tables

- dimtable_all
   -  For all implemented fields output a file with the following data for level 1

      D SL2-all SL2-cusp GL2-all GL2-cusp NGL2-all NGL2-cusp

      where D = field discriminant, G-all and G-cusp are dimensions of
      the homology and cuspidal homology for G = SL(2,O_K), G =
      GL(2,O_K), and G = NGL(2,O_K), the latter being the normaliser of
      GL(2,O_K) in GL(2,K), hence only relevant for even class number
      (otherwise GL=NGL).

- dimtabnew
   -  Table of dimensions of Bianchi cusp forms at level N with trivial character

- dimnewsplit
   -  Table of dimensions of Bianchi cusp forms at level N with trivial character, split by dimension

- dimtabeis
   -  Table of dimensions of homology at level N with trivial character (cuspidal and Eisenstein)

- dimtabtwist
   -   Table of dimensions of Bianchi cusp forms at level N with trivial character
        showing split by self-twist characters

## Programs to compute / display newforms of arbitrary dimension

- make_nsp, make_nsp_loop
   -   Program for creating Newspaces and general (d-dimensional) newforms

- display_nsp, display_nsp_loop
   -  Read and display precomputed Newspaces and general (d-dimensional) newforms

- list_nsp, list_nsp_loop
   -   Read and compactly display precomputed general (d-dimensional) newforms

## Miscellaneous / experimental

- rewrite_eigs
   -  Utility to rewrite newforms/<field_label>/* files for a range of levels.
      Only to be used when the schema for these files changes, so the
      data is read under the old schema and written under the new.

- lf1_periods
   -  Experimenting with L-value/period ratios

- basechange
   -  dimension and splitting of (non-)base-change forms for Galois stable levels


## shell scripts

- run_hom.sh
   - script to run swan_hom_test on one field to aid parallelisation
- run_makenf
   - script to run makenf1 on a range of levels for one field in binary blocks by norm
- run_makenf_loop
   - script to run makenf_loop on a range of levels for one field
- makenf_hybrid
   - script to run makenf on levels of one norm for one field
- makenf1
   - script to run makenf on one level for one field
- makenf1_hybrid
   - script to run makenf on one level for one field

- demo.sh
   - demonstration program
