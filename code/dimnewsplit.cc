// DIMNEWSPLIT.CC  -- Table of dimensions of Bianchi cusp forms at level N with trivial character, split by dimension

// Columns:  Field Weight(2) Level nnf dims

// where nnf = number of Galois orbits of cusp forms with trivial character
//          dims = list of nnf dimensions of these

// Inputs (prompted for):
// d = field
//  max_norm = upper bound on level norm

// This program requires precomputed newspace data for all levels of
// norm in the range.

#include "qidloop.h"
#include "newforms.h"
scalar modulus = default_modulus<scalar>();

vector<int> input_dims_from_file(const Qideal& N, int verb=0);

const int debug=0;

int main ()
{
  long d, maxpnorm(2000);
  cerr << "Enter field: " << flush;  cin >> d;
  if (!check_field(d))
    {
      cerr<<"field must be one of: "<<valid_fields<<endl;
      exit(1);
    }
  scalar ch(0);

  long min_norm=1, max_norm; Quad n;
  int both_conj=1;

  cerr<<"Enter max norm for Quad loop: ";
  cin >> max_norm;
  cerr<<endl;

  Quad::field(d,maxpnorm);

  cout << "# Table of numbers and dimensions of ";
  if (ch!=0) cout<<"mod "<<ch<<" ";
  cout<<"weight 2 Bianchi cuspidal newforms for GL2 over Q(sqrt(-"<<d<<"))" << endl;
  if (Quad::class_group_2_rank>0)
    cout<<"# (with trivial character)"<<endl;
  cout << "# Field\tWeight\tLevel\t";
  cout << "new dimension\t";
  cout << "#newforms\tdimension(s)" << endl;

  Qidealooper loop(min_norm, max_norm, both_conj, 1); // sorted within norm
  while( loop.not_finished() )
   {
     Qideal N = loop.next();
     string level_label = label(N);

     // We don't use the main Newspace constructor which reads all the
     // data from file including all the aP
     auto dims = input_dims_from_file(N, debug);
     int ndims = dims.size();
     int newdim = std::reduce(dims.begin(), dims.end(),0);

     cout <<  d << "\t2\t";   // field and weight
     cout << level_label<<"\t";  // level
     cout << newdim << "\t\t";
     cout << ndims << "\t\t";
     // cout << dims << "\t";
     vec_out(cout, dims, "", "");
     cout << endl;
   }
}

vector<int> input_dims_from_file(const Qideal& N, int verb)
{
  vector<int> dims; // will hold list of dims to be returned

  // create filename and open input file:
  string level_label = label(N);
  stringstream s;
  s << newspaces_directory() << "/" << level_label;
  string fname = s.str();
  ifstream fdata(fname.c_str());
  if (!fdata.is_open())
    {
      cerr << "File " << fname << " not available for Newspace input" << endl;
      return dims;
    }
  string flabel, llabel;
  fdata >> flabel; // read field label
  assert (flabel==field_label());
  fdata >> llabel; // read level label
  assert (llabel==level_label);

  int nhnf;           // number of homological newforms
  fdata >> nhnf; // read no. of homological newforms
  if (verb)
    cout << "-> Level "<<level_label<<" has " << nhnf << " homological newforms in "<<fname<<endl;
  if (nhnf==0)
    {
      fdata.close();
      return dims; // empty
    }

  vector<int> hdims(nhnf); // read list of their dimensions

  fdata >> hdims;
  if (verb)
    cout << "homological  dims: " << hdims <<endl;

  int n2r = Quad::class_group_2_rank;
  if (!n2r)
    return hdims;
  int nchi = 1<<n2r;
  int nchi2 = nchi/2;

  // read full dimensions
  vector<int> fdims(nhnf);
  fdata >> fdims;
  if (verb)
    cout << "full dims: " << fdims <<endl;

  // read trivial character flags
  vector<int> triv_char_flags(nhnf);
  fdata >> triv_char_flags;
  if (verb)
    cout << "trivial character flags: " << triv_char_flags <<endl;

  // count number of homological newforms with trivial character
  int nhnftc = std::reduce(triv_char_flags.begin(), triv_char_flags.end(), 0);
  if (verb)
    cout << nhnftc << " homological newforms have trivial character" <<endl;
  if (!nhnftc)
    return dims; // empty

  // read and discard self-twist discriminants
  vector<INT> CMDs(nhnf);
  fdata >> CMDs;

  // count number of trivial char newforms with multiplicities
  int n = 0;
  for (int i=0; i<nhnftc; i++)
    n += (1+triv_char_flags[i])  * nchi2 * hdims[i]/fdims[i];
  dims.resize(n);
  if (verb)
    cout << "Reading a list of " << n << " dimensions with multiplicity " << endl;

  // read in the dimensions:
  fdata >> dims;
  if (verb)
    cout << "Dimensions of trivial character newforms (with multiplicity): " <<  dims << endl;

  fdata.close();
  return dims;
}


