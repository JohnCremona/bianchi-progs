// FILE DISPLAY_NSP.CC:  Read and display precomputed Newspaces and general (d-dimensional) newforms
/////////////////////////////////////////////////////////////////////////////////

//#define LOOPER
#ifdef LOOPER
#include "qidloop.h"
#endif
#include "newspace.h"

#define MAXPRIME 10000

// Switch on//off different formats for eigenvalue display.  Integral
// coords is most compact but relative or absolute are more
// human-readable.

const int SHOW_AP_RELATIVE = 0;
const int SHOW_AP_ABSOLUTE = 0;
const int SHOW_AP_INT_COORDS = 1;

int main()
{
  cout << "Program display_nsp: read and display precomputed Bianchi newspaces and newforms of arbitrary dimension." << endl;
  eclib_pari_init();

  long d, maxpnorm(MAXPRIME);
  cerr << "Enter field: " << flush;
  cin >> d;
  if (d<1)
    {
      cout << "Field parameter d must be positive for Q(sqrt(-d))" << endl;
      exit(0);
    }
  Quad::field(d,maxpnorm);
  Quad::displayfield(cout);
  int n2r = Quad::class_group_2_rank;
  int C4 = is_C4();
  int triv_char_only = !C4;

  Quad n;
  Qideal N;
#ifdef LOOPER
  long firstn, lastn;
  cerr<<"Enter first and last norm for levels: ";
  cin >> firstn >> lastn;

  Qidealooper loop(firstn, lastn, 1, 1); // 1 = both conjugates; 1 = sorted within norm
  while( loop.not_finished() )
    {
      N = loop.next();
#else
  while(cerr<<"Enter level (ideal label or generator): ", cin>>N, !N.is_zero())
    {
#endif
      cout << endl;

      string Nlabel = label(N);
      cout << ">>>> Level " << Nlabel <<" = "<<gens_string(N)<<", norm = "<<N.norm()<<" <<<<" << endl;

      Newspace NS;
      int verbose = 0;
      NS.input_from_file(N, verbose);
      int nnf = NS.nforms();
      cout << nnf << (nnf==1? " newform" : " newforms");
      if (n2r) cout << " up to unramified quadratic twist";
      if (nnf)
        {
          vector<int> dims = NS.dimensions(1); // full, not just principal
          cout << " of dimension " << dims;
        }
      int nnf_triv_char = NS.nforms_triv_char();
      if (n2r)
        cout << ", of which " << nnf_triv_char
             << (nnf_triv_char==1? " has": " have")
             << " trivial character";
      cout << endl <<endl ;

      int show_aP =  // display aP ( sum of 1 for relative, 2 for absolute, 4 for integral)
        SHOW_AP_RELATIVE + 2*SHOW_AP_ABSOLUTE + 4*SHOW_AP_INT_COORDS ;

      int show_AL = 1; // do display AL
      int show_princ = 0; // do not display principal eigs
      int show_traces = 0; // do not display traces
      NS.display_newforms(show_aP, show_AL, show_princ, show_traces, triv_char_only);

      if (n2r && nnf_triv_char)
        {
          NS.add_unram_quadratic_twists();
          cout << "Full eigensystems for forms with trivial character"
               << ", including unramified quadratic twists (up to Galois conjugacy)"
               << endl<<endl;
          NS.display_newforms(show_aP, show_AL, show_princ, show_traces, 1);
        }
    }     // end of level loop
  cout << endl;
  flint_cleanup_master();
  exit(0);
}   // end of main()
