// FILE NEWSPACE.CC: implementation of classes Newspace and Newform for newforms of any dimension
//////////////////////////////////////////////////////////////////////////

#include "newspace.h"
#include "oldforms.h"
#include "qidloop.h"

newform_comparison newform_cmp;

#define genus_class_triviality_bound 10 // if aP=0 for this number of
                                        // good primes in a genus
                                        // class then we assume that a
                                        // newform is self-twist and
                                        // all aP for P in this class
                                        // are 0.

// Degree bound: fields of degree up to this will be reduced via
// polredabs (giving a canonical defining polynomial); above this only
// polredbest will be used.
const int POLREDABS_DEGREE_UPPER_BOUND = 10;

// When this is set, use the old spaces info read in from file, with
// the correct multiplicities even when there are self-twist newforms
// at lower levels, to compute the new char poly of any linear
// combination of principal Hecke operators.

// Otherwise, use recursion to find the new polys. This does not
// always get the multiplicities right when there are self-twist
// newforms at lower levels (which can only happen when the class
// number is even).

#define USE_OLD_SPACES

// For class group C4 only, return v where v[i] is the index of ideal
// class c^i for one generator class c
vector<int> C4classes()
{
  if (is_C4())
    {
      // an ideal in class c which generates the class group:
      Qideal Pc = Quad::class_group_2_cotorsion[1];
      // The ideal classes are labelled 0,1,2,3 with 0 for principal but the order varies:
      return {0, Pc.ideal_class(), (Pc*Pc).ideal_class(), Pc.conj().ideal_class()};
    }
  else
    {
      cerr << "Cannot call C4classes() unless the class group is C4" << endl;
      return {};
    }
}

Newform::Newform(Newspace* x, int ind, const ZZX& f, int verbose)
  :N(x->N), nsp(x), index(ind), lab(codeletter(ind-1))
{
  d = deg(f);
  string fstring = str(f);
  if (verbose)
    {
      cout << "Constructing Newform from factor f = "<< fstring <<" of degree "<<d<<endl;
      cout << "Finding kernel of f(T)..."<<endl;
    }
  // In computing f(T), since T is scaled by Hden and f(X) is not,
  // we evaluate Hden^d * f(X/Hden) at T.

  auto fT = to_mat_I(evaluate(scale_poly_up(f, nsp->Hden), nsp->T_mat));
  // cout << "fT =\n" << fT << endl;
  S = kernel(fT);
  // cout << "ker(fT) has basis\n" << S.bas() << endl;
  if(S.dim()!=d)
    {
      cout<<"Problem: eigenspace has wrong dimension "<<S.dim()<<", not "<<d<<endl;
      exit(1);
    }
  Sdenom = (nsp->Hden) * to_ZZ(S.den());
  key_symbol = nsp->H1->freemods[S.pivs()[1] -1];
  if (verbose)
    {
      cout<<"Finished constructing subspace S of dimension "<<d
          <<", absolute denom = "<<Sdenom<<endl;
      cout << "key_symbol = " << key_symbol << endl;
      cout<<"Computing A, the restriction of T..." <<flush;
    }
  Qmat A = Qmat(to_mat_m(transpose(restrict_mat(to_mat(nsp->T_mat),S))), Sdenom);
  if(verbose)
    cout<<"done. Checking its char poly..."<<endl;

  // Check that (scaled) charpoly(A) = f
  ZZX cpA = reduce_poly(A.charpoly(), nsp->Hmod);
  if (cpA != f)
    {
      cout<<endl;
      cout<<"Error: f(X) =            "<<fstring<<endl;
      cout<<"but scaled_charpoly(A) = "<<str(cpA)<<endl;
      exit(1);
    }

  if(verbose)
    {
      cout<<"done."<<endl;
      cout<<"A (the matrix of T restricted to S) = \n" << A <<endl;
      cout<<"f(X) is the min poly of A"<<endl;
    }

  // compute projcoord, precomputed projections the basis of S
  projcoord = nsp->H1->FR.get_coord() * S.bas();

  // Compute Hecke field basis (expressing the basis on which we will
  // express eigenvalues w.r.t. the power basis on the roots of f)

  if (d==1)
    {
      F0 = new Field(); // FieldQQ;
      F  = new Field(); // FieldQQ;
      Fiso = FieldIso(*F0, *F, mat_m::identity_matrix(d));
    }
  else
    {
      string var = codeletter(index-1);
      Qmat bcMi; // not used (inverse of bcM)
      F0 = new Field(A, bcMi, bcM, var, verbose>1);
      int canonical = (d<=POLREDABS_DEGREE_UPPER_BOUND);
      if (verbose)
        {
          cout << "Applying "
               << (canonical? "polredabs": "polredbest")
               << " to field " << *F0 << endl;
          if (!canonical)
            {
              cout << "Not applying polredabs as degree is greater than "
                   << POLREDABS_DEGREE_UPPER_BOUND <<endl;
            }
        }
      F = new Field();
      Fiso = F0->reduction_isomorphism(var, *F, canonical);
      bcM = Fiso.matrix()*bcM;
      // cerr << "bcM = " << bcM << endl;
      if (Fiso.is_nontrivial() && verbose)
        {
          cout << "[replacing original Hecke field with polynomial " << ::str(F0->poly())
               << "\n with "
               << (canonical? "polredabs": "polredbest")
               << " reduced field with polynomial " << ::str(F->poly()) << "]" << endl;
        }
    }
  if (verbose)
    {
      cout <<"Principal Hecke field data:" << endl;
      cout << *F << endl;
    }

  // Compute character values
  int n2r = Quad::class_group_2_rank;
  if (n2r)
    {
      epsvec.resize(nsp->eps_ops.size());
      std::transform(nsp->eps_ops.begin(), nsp->eps_ops.end(), epsvec.begin(),
                     [this](const matop& op){return (eps(op)>0?+1:-1);});
      if (verbose)
        cout<<"genus char values: "<<epsvec<<endl;
      triv_char = std::all_of(epsvec.cbegin(), epsvec.cend(), [](int i) { return i == +1; });
    }
  else
    triv_char=1;

  bc = (N.is_Galois_stable()? -1 : 0);
  bct = -1;  // means unknown
  cm = 1;    // means unknown
  sfe = 0;   // means unknown

  // Initialise book-keeping data for eigenvalue computation
  HFrel = new FieldMQExt(*F);
  // cout << "HFrel set to " << HFrel << " with field pointer " << HFrel->base() << endl;
  possible_self_twists = (triv_char? nsp->possible_self_twists_triv_char : nsp->possible_self_twists );
  int self_twist_possible = !possible_self_twists.empty();
  if (verbose && n2r)
    {
      if (self_twist_possible)
        cout << "Possible self-twist discriminants: " << possible_self_twists << endl;
      else
        cout << "Self-twist not possible at this level" << endl;
    }
  self_twist_flag = (self_twist_possible ? -1 : 0); // -1 means not yet decided
  genus_class_trivial_counter.resize(1<<n2r, 0);
  genus_classes_nonzero.resize(1,0);
  genus_classes_no_ext.resize(1,0);
  genus_class_ideals.resize(1,Qideal(ONE));
  genus_class_no_ext_ideals.resize(1,Qideal(ONE));
  genus_class_aP.resize(1,FieldMQElement((*F)(1), *HFrel, 0));
}

// Constructor which will read from file
Newform::Newform(Newspace* x, int i, int verbose)
  :N(x->N), nsp(x), index(i), lab(codeletter(i-1))
{
  if (verbose)
    cout << "Constructing Newform from file data "<< endl;
  if (!input_from_file(verbose))
    cerr << "Unable to read Newform " << lab << endl;
}

string Newspace::short_label()
{
  return level_label;
}

string Newform::short_label() const
{
  return nsp->short_label() + lab;
}

string Newspace::long_label()
{
  return field_label() + string("-") + level_label;
}

string Newform::long_label() const
{
  return nsp->long_label() + lab;
}

string Newspace::conj_label() const
{
  Qideal Nbar = N.conj();
  return label(Nbar);
}

string Newform::conj_label() const
{
  return nsp->conj_label() + lab;
}

string Newspace::long_conj_label() const
{
  return field_label() + string("-") + conj_label();
}

string Newform::long_conj_label() const
{
  return nsp->long_conj_label() + lab;
}

// eigenvalue of a general principal operator:
vec Newform::applyop(const matop& T) const
{
  return nsp->H1->applyop(T, key_symbol, projcoord);
}

FieldElement Newform::eig(const vec& v) const
{
 if (d==1)
    return (*F0)(bigrational(to_ZZ(v[1]),Sdenom));
  else
    return (*F)(bcM*Qvec(to_vec_m(v), Sdenom));
}

FieldElement Newform::eig(const matop& T) const
{
  return eig(applyop(T));
 }

// eigenvalue of AutoHeckeOp(P):
FieldElement Newform::ap(const Quadprime& P) const
{
  return eig(AutoHeckeOp(P,N));
}

// eigenvalue +-1 of a scalar involution operator
int Newform::eps(const matop& T) const // T should be a scalar +- identity
{
  FieldElement e = eig(T);
  if (e.is_one())
    return 1;
  if (e.is_minus_one())
    return -1;
  cerr << "eps(" << T.name() << ") returns " << e << ", not +1 or -1" << endl;
  exit(1);
}

// eigenvalue of a (good) prime from aPmap if P is in there;
// otherwise either raise an error.
FieldMQElement Newform::eig(const Quadprime& P) const
{
  auto it = aPmap.find(P);
  if (it!=aPmap.end())
    return it->second;
  cerr << "aP for P="<<P<<" not yet computed" << endl;
  return FieldMQElement();
}

// coefficient in HFabs of integral ideal M from aMmap or computed (and
// stored in aMmap) using multiplicative relations. Trivial character
// only.
FieldElement Newform::aM(Qideal& M) // not const Qideal& as we factor it
{
  if (!(is_C4() ||triv_char))
    {
      cout << "General Fourier coefficients only implemented for forms with trivial character!" << endl;
      return (*HFabs)(0);
    }

  // return cached value if we have it
  auto it = aMmap.find(M);
  if (it!=aMmap.end())
    return it->second;

  // otherwise compute it using multiplicative relations from
  // precomputed prime coefficients
  FieldElement a;
  if (M.norm().is_one())
    a = (*HFabs)(1);
  else
    {
      Factorization Mfac = M.factorization();
      if (Mfac.is_prime_power())
        {
          Quadprime P = Mfac.prime(0);
          int good = !P.divides(N);
          int e = Mfac.exponent(0);
          // aPmap has the aP for bad P as well as good, from compute_AL_eigs()
          FieldElement aP = aPmap_abs[P];
          FieldElement nP = (*HFabs)(to_ZZ(P.norm()));
          switch (e) {
          case 1: // prime
            a = aP;
            break;
          case 2: // a(P^2) = a(P)^2+N(P)
            a = aP*aP;
            if (good)
              a += nP;
            break;
          default: // general case a(P^e) = a(P)*a(P^(e-1)) + N(P)*a(P^(e-2))
            Qideal MoverP = M/P;
            a = aP*aM(MoverP);
            if (good)
              {
                MoverP /= P;
                a -= nP*aM(MoverP);
              }
          }
        } // end of prime power case
      else
        {
          Qideal Q = Mfac.prime_power(0);
          Qideal MoverQ = M/Q;
          a = aM(Q) * aM(MoverQ);
        }
    }
  aMmap[M] = a;
  return a;
}

// Assuming aPmap filled, fill aMmap (Fourier coefficients)
void Newform::compute_coefficients(int ntp, int verbose)
{
  if (!(is_C4() || triv_char) && verbose)
    {
      cout << "General Fourier coefficients only implemented for forms with trivial character!" << endl;
      return;
    }

  if (aPmap.empty())
    compute_eigs(ntp, verbose);

  // Compute a(M) for M of norm up to maxP (the max N(P) for which we
  // have aP).  NB trace_list[0] is the trace of a(1) which should be
  // the absolute Hecke field degree
  Qidealooper Iloop(1, I2long(maxP), 1, 1); // 1: both conjugates; 1: sorted
  while (Iloop.not_finished())
    {
      Qideal I = Iloop.next();
      FieldElement a = aM(I); // computes and caches aI
      trace_list.push_back(a.trace().num()); // traces of coefficients are integral
    }
}

// Principal eigenvalue of AutoHeckeOp(P) for a good prime P, from
// stored aP in aPmap.  Only implemented for trivial character
// (where this is the eigenvalue of P or P^2) or C4 class group.
// 'biglevel' is a multiple of the current level, auxiliary ideals A
// must be coprime to this, not just to the current level

//#define DEBUG_EIGPAUTO

FieldElement Newform::eigPauto(Quadprime& P, const Qideal& biglevel, int verb) const
{
#ifdef DEBUG_EIGPAUTO
  verb = 1;
#endif
  int n2r = Quad::class_group_2_rank;
  if (verb)
    cout << "In eigPauto(P) with P = " << P << endl;
  FieldMQElement aP = eig(P);
  if (verb)
    cout << " - stored eig for P is " << aP << endl;
  FieldElement a = aP.base();
  if (n2r==0) // odd class number case is easy
    {
      if (verb)
        cout << " - odd class number, returning aP = " << a << endl;
      return a;
    }
  if (triv_char)
    {
      Quadprime PP=P;
      if (PP.genus_class()==0) // then there is no sqrt factor
        {
          if (verb)
            cout << " - trivial genus class, returning aP = " << a << endl;
        }
      else
        {
          ZZ p(I2long(P.norm())); // stupid conversion from INT to ZZ
          a = (aP*aP).base(); // (a_P)^2
          if (verb)
            cout << " - non-trivial genus class, aP^2 = " << a << endl;
          a = a - p;
          if (verb)
            cout << " - hence a_{P^2} = " << a << endl;
        }
      return a;
    }
  if (is_C4())
    // C4 class group, character chi_1, values on classes 0,1,2,3 are 1,i,-1,-i
    // The ideal classes are labelled 0,1,2,3 with 0 for principal but the order varies:
    {
      vector<int> C4C = C4classes();
#ifdef DEBUG_EIGPAUTO
      cout << "classes 1,c,c^2,c^3 are " << C4C << endl;
#endif
      int ic1 = C4C[1], ic2 = C4C[2], ic3 = C4C[3];
      int cP = P.ideal_class();
      if (cP==0) // principal
        {
          if (verb)
            cout << " - principal, returning aP = " << a << endl;
          return a;
        }
      if (cP==ic2) // Return the eig of T(P)T(A,A)
        {
          Qideal A = P.sqrt_coprime_to(biglevel);
          int cA = A.ideal_class(); // c or c^3
          assert ((cA==ic1) || (cA==ic3));
          // Here [A]^2=[P] implies [A] = c or c^3, so chi(A)=i or -i;
          // so the eig of T(P)T(A,A) is aP*i or -aP*i;
          // and aP=a*i, so aP*i=-a, so we return -a or +a respectively.
          if (cA==ic1)
            a = -a;
          return a;
        }
      // now cP = ic1 or ic3 and we return the eig of T(P^2)T(A,A)
#ifdef DEBUG_EIGPAUTO
      assert ((cP==ic1) || (cP==ic3));
      cout << "[P] = "  << cP << endl;
#endif
      Qideal A = P.equivalent_mod_2_coprime_to(biglevel,1);
      int cA = A.ideal_class(); // c or c^3
#ifdef DEBUG_EIGPAUTO
      assert ((cA==ic1) || (cA==ic3));
      cout << "A = "  << A << endl;
      cout << "[A] = "  << cA << endl;
#endif
      // a_P     = a*sqrt(r)*(1+/-i)
      // (a_P)^2 = +/- 2*a^2*r*i
#ifdef DEBUG_EIGPAUTO
      cout << "(aP)^2 = "  << aP*aP << endl;
#endif
      a = (aP*aP).base(); // =  (a_P)^2/i
#ifdef DEBUG_EIGPAUTO
      cout << "(aP)^2 / i = "  << a << endl;
#endif
      ZZ p(I2long(P.norm())); // stupid conversion from INT to ZZ
      if (cP==ic1)
        a -= p;
      else
        a += p;
#ifdef DEBUG_EIGPAUTO
      cout << "(a_{P^2}) / i = "  << a << endl;
#endif
      // Now a =  a_{P^2} / i
      if (cA==ic1)
        a = -a;
#ifdef DEBUG_EIGPAUTO
      cout << "(a_{P^2}) *chi(A) = "  << a << endl;
#endif
      // Now a = a_{P^2}*chi(A)
      return a;
    }
  cerr << "Newform::eigPauto() only implemented for forms with trivial char or class group C4" << endl;
  return FieldElement(*F);
}

// Principal eigenvalue of a linear combination of the above:
FieldElement Newform::eig_lin_comb(const vector<Quadprime>& Plist, const vector<scalar>& coeffs,
                                   const Qideal& biglevel, int verb) const
{
#ifdef DEBUG_EIGPAUTO
  cout << "In eig_lin_comb() with\n Plist = "  << Plist
       << "\ncoeffs = " << coeffs << endl;
#endif
  FieldElement a((*F)(0));
  auto Pi = Plist.begin();
  auto ci = coeffs.begin();
  while (Pi!=Plist.end())
    {
      ZZ c = to_ZZ(*ci++);
      Quadprime P = *Pi++;
      if (c!=0)
        {
          auto aP = eigPauto(P, biglevel, verb);
          a += aP * c;
#ifdef DEBUG_EIGPAUTO
          cout << " - adding " << c << "*" << aP << " = " << aP*c << endl;
          cout << " - sum is now " << a << endl;
#endif
        }
    }
#ifdef DEBUG_EIGPAUTO
  cout << "eig_lin_comb() = "  << a << endl;
#endif
  return a;
}

// Characteristic polynomial of such a linear combination:
ZZX Newform::char_pol_lin_comb(const vector<Quadprime>& Plist, const vector<scalar>& coeffs,
                               const Qideal& biglevel, int verb) const
{
  return eig_lin_comb(Plist, coeffs, biglevel, verb).charpoly();
}

//#define DEBUG_BC

void Newform::check_base_change(void)
{
  if (bct!=-1) // already set
    return;
  if(!(N.is_Galois_stable()))
    {
      bc = 0;
      // may still be bct
    }
  if (aPmap.empty())
    {
      cerr << "Cannot check for base change: no aP computed!" << endl;
      return;
    }
  bc = 1;       // will set to 0 if not bc
  bct = 1;      // will set to 0 if not bct (NB bc=1 implies bct=1 by convention)
  for (auto PaP : aPmap)
    {
      if (!bct)
        break; // then alo bc==0
      Quadprime P = PaP.first;
      FieldMQElement aP = PaP.second;
#ifdef DEBUG_BC
      cout<<"P = "<<P<<" has aP="<<aP<<endl;
#endif
      if(P.is_Galois_stable()) // this prime is inert or ramified
        continue;
      if(P.divides(N))
        continue;
      Quadprime Pbar = P.conj();
      if(Pbar.divides(N))
        continue;
      auto it = aPmap.find(Pbar);
      if (it==aPmap.end()) // the conjugate aP is not known
        continue;
      FieldMQElement aPbar = it->second;
#ifdef DEBUG_BC
          cout<<"Pbar = "<<Pbar<<" has aPbar = "<<aPbar<<endl;
#endif
          if(aP!=aPbar) // aP, aP differ
            {
#ifdef DEBUG_BC
              cout<<"Different -- not base-change"<<endl;
#endif
              bc = 0;
              if (aP!=-aPbar) // aP, aP differ even up to sign
                {
#ifdef DEBUG_BC
                  cout<<"Different up to sign -- not base-change"<<endl;
#endif
                  bct = 0;
                }
            }
    }
#ifdef DEBUG_BC
  if (bc)
    cout<<"Base-change"<<endl;
  else if (bct)
    cout<<"Not base-change, but base-change up to twist"<<endl;
  else
    cout<<"Not base-change even up to twist"<<endl;
#endif
  return;
}

Newspace::Newspace(homspace* h1, int maxnp, int maxc, int triv_char_only, int verb)
  : verbose(verb), H1(h1), split_ok(0)
{
  N = H1->N;
  level_label = label(N);
  if(verbose)
    cout << "In Newspace constructor at level " << level_label << " = " << N << endl;
  dimH = H1->h1dim();
  cdimH = H1->h1cuspdim();
  cdimH_tc = H1->trivial_character_subspace_dimension(1); // cuspidal=1
  Hden = to_ZZ(H1->h1cdenom());
  Hmod = to_ZZ(H1->hmod);
  Ndivs = alldivs(N, 1); // 1 for proper, i.e. excude N itself
  badprimes = N.factorization().sorted_primes();
  possible_self_twists = N.possible_unramified_twists(0);
  possible_self_twists_triv_char = N.possible_unramified_twists(1);

  if(verbose && Hden>1)
    cout<<"H has dimension "<<dimH<<", cuspidal dimension "<<cdimH<<", denominator "<<Hden<<endl;

  if (cdimH==0)
    {
      if (verbose)
        cout << "Cuspidal dimension is 0, so newspace is trivial" << endl;
      split_ok = 1;
      return;
    }

  if (triv_char_only && cdimH_tc==0)
    {
      if (verbose)
        cout << "Trivial character cuspidal dimension is 0, so trivial character newspace is trivial" << endl;
      split_ok = 1;
      return;
    }

  // Make the unramified quadratic character operators
  t2ideals = make_nulist(N);
  eps_ops.resize(t2ideals.size());
  std::transform(t2ideals.begin(), t2ideals.end(), eps_ops.begin(),
                 [this](Qideal& A){return CharOp(A, N);});
  if (verbose&& t2ideals.size())
    {
      cout << "Unramified quadratic character operators: ";
      for (auto T: eps_ops) cout << T.name() << " ";
      cout << endl;
    }
  // Find the splitting operator (sets split_ok)
  find_T(maxnp, maxc, triv_char_only);
  // Construct the newforms if that succeeded
  if (split_ok)
    {
      if (verbose)
        {
          cout << "Using splitting operator T = " << T_name << endl;
          cout << "Number of irreducible components is " << factors.size() << endl;
        }
      int i=1;
      newforms.reserve(factors.size());
      for (const auto& f: factors)
        {
          // The index i is stored in the newform on construction, but
          // these will change when we sort them
          newforms.push_back(Newform(this, i, f, verbose));
          ++i;
        }
    }
  else
    // abort if not
    cout << "Unable to find a suitable splitting operator!" << endl;

  // Sort the newforms (by character, dimension, polynomial; we have no traces yet)
  sort_newforms();
}

// sort the list of newforms using newform_cmp
void Newspace::sort_newforms()
{
  // Sort the newforms (by character, dimension, polynomial)
  std::sort(newforms.begin(), newforms.end(), newform_cmp);
  int i=1;
  for (Newform& f: newforms)
    f.set_index(i++);
}

// constructor from file
Newspace::Newspace(const Qideal& level, int verb)
  :verbose(verb), N(level)
{
  if (verb)
    cout << "In Newspace constructor, about to read from file..." << flush;
  int input_ok = input_from_file(level, verb);
  if (verb && input_ok)
    cout << "done. Newspace read from file" << endl;
  if (!input_ok)
    cout << "No file found for Newspace at level " << level << endl;
}

// Compute the char poly of T on the new cuspidal subspace using the
// oldspaces to obtain the old factors with correct multiplicities.

// If triv_char=0: requires oldspace data for forms with all genus
// characters, so will only work over fields where this is
// implemented.

// If triv_char=1: only requires oldspace data for forms with
// trivial genus characters, so works over all fields.
ZZX Newspace::new_cuspidal_poly(const vector<Quadprime>& Plist, const vector<scalar>& coeffs,
                                const gmatop &T, int triv_char)
{
  // This will use the caches
  if (verbose>1)
    cout << "In new_cuspidal_poly() with T = " <<T.name()
         << ", triv_char = " << triv_char << endl;

  // Get/compute the char poly of T on the cuspidal subspace /
  // cuspidal, trivial character, subspace
  ZZX f_all = get_poly(N, T, 1, triv_char, H1->modulus); // cuspidal=1
  if (verbose>1)
    {
      cout << "f_all = " << str(f_all) << endl;
      display_factors(f_all);
    }
  ZZX f_old;
  set(f_old); // set = 1
  if (verbose>1)
    cout << "Reading oldform data for properly dividing levels " << Ndivs << endl;

  for (auto D: Ndivs) // Ndivs contains all *proper* D|N
    {
      Newspace NSD(D, verbose>1); // will read from file
      int nnfD = NSD.nforms();
      if (verbose>1)
        cout << "Newspace at level " << label(D) << " read from file: "
             << nnfD << " newforms" <<endl;
      if (nnfD==0)
        continue;
      Qideal M = N/D;
      vector<Qideal> divs = alldivs(M);
      int m_default = divs.size();
      if (verbose>1)
        cout << "# divisors of N/D is " << m_default <<endl;
      for (const auto& form: NSD.newforms)
        {
          if (form.triv_char==0 && triv_char)
            continue;
          ZZX f_D = form.char_pol_lin_comb(Plist, coeffs, N, verbose>1);
          if (verbose>1)
            {
              cout << "char poly for oldform " << form.label_suffix()
                   << " is f_D = " << str(f_D) << endl;
              display_factors(f_D);
            }
          INT CMD = form.self_twist_discriminant();
          int m = (CMD.is_zero()? m_default : old_multiplicity(CMD,  divs));
          if (verbose>1)
            cout << "multiplicity m = " << m << endl;
          for (int i=0; i<m; i++)
            f_old *= f_D;
        }
    }
  if (verbose>1)
    {
      cout << "The product of all old polys is " << str(f_old) << endl;
      display_factors(f_old);
    }
  //essentially f_new = f_all / f_old; but checking divisibility
  ZZX f_new, rem;
  DivRem(f_new, rem, f_all, f_old);
  if (!IsZero(rem))
    {
      cout << "Problem in Newspace::new_cuspidal_poly() at level "<<level_label<<endl;
      cout << "Operator " << T.name() << " has full poly" << endl;
      display_factors(f_all);
      cout << "and old poly" << endl;
      display_factors(f_old);
      cout << " which does not divide the full poly. " << endl;
      exit(1);
    }

  // cache this new poly
  string NT = NTkey(N,T);
  if (verbose)
    cout<<"Caching new cuspidal poly [triv_char=" << triv_char << "] for " << NT << ": " << str(f_new) << endl;
  if (triv_char)
    tc_new_cuspidal_poly_dict[NT] = f_new;
  else
    new_cuspidal_poly_dict[NT] = f_new;

  return f_new;
}

// Return true iff this combo of ops T has char poly on the new
// cuspidal subspace which is squarefree and coprime to both the old
// cuspidal poly and the full Eisenstein poly. f_new is set to the new
// cuspidal poly. If triv_char=1 then same for the char poly of T on
// the new cuspidal trivial-character subspace, in which case f_new
// must also be coprime to the char poly of T on the new cuspidal
// nontrivial char subspace.
int Newspace::valid_splitting_combo(const vector<Quadprime>& Plist, const vector<scalar>& coeffs,
                                    const gmatop &T, int triv_char, ZZX& f_new)
{
  // f_new is the char poly of T on either the new cuspidal subspace,
  // or the trivial character subspace of that:
  f_new = new_cuspidal_poly(Plist, coeffs, T, triv_char);
  if (!IsSquareFree(f_new))
    {
      if (verbose>1)
        cout << "\n NO: new Hecke polynomial "<<str(f_new)
             << " for " << T.name() << " is not squarefree" << endl;
      return 0;
    }
  // f_full is the char poly of T on the full space (not just the
  // cuspidal subspace, or the new subspace, or (if triv_char==1) just
  // the trivial character subspace:
  ZZX f_full = get_poly(N, T, 0, 0, H1->modulus); // cuspidal=0, triv_char=0

  // Hence the quotient f_other is the char poly of T on the
  // complement of the new cuspidal (or new cuspidal trivial char0
  // subspace.  We want f_new to be coprime to this:
  ZZX f_other = f_full / f_new;
  if (!AreCoprime(f_new, f_other))
    {
      if (verbose>1)
        cout << "\n NO: new Hecke polynomial "<<str(f_new)
             << " for " << T.name()
             <<" is not coprime to old Hecke polynomial * Eisenstein polynomial"<<str(f_other)<<endl
             <<" (full polynomial is "<<str(f_full)<<")"<<endl;
      return 0;
    }
  if (verbose>1)
    cout << "\n YES: new Hecke polynomial for " << T.name()
         << " is squarefree and coprime to old * Eisenstein Hecke polynomial" << endl;
  return 1;
}

// Find a linear combination T of up to maxnp operators (T_{A,A} or
// T_P) with coefficients up to maxc, whose char poly on the new
// cuspidal subspace is squarefree and coprime to its char polys on
// the oldspace and non-cuspidal subspace.  If triv_char_only==1, T
// must have squarefree char poly on the trivial character new
// cuspidal subspace and also be coprime to its char poly on the
// nontrivial char part of the newspace.
//
// This function manages the linear combinations, withe the validity
// testing done by valid_splitting_combo().
//
// Set split_ok=1 if successful else 0.

void Newspace::find_T(int maxnp, int maxc, int triv_char_only)
{
  split_ok = 0;
  // vector<Quadprime> Plist = make_goodprimes1(N, maxnp, 1, 2); // only_one_conj, only P in square classes
  vector<Quadprime> Plist = make_goodprimes1(N, maxnp, 1, 0); // only_one_conj, all good P
  vector<matop> TPlist(maxnp);
  std::transform(Plist.begin(), Plist.end(), TPlist.begin(),
                 [this](Quadprime P){return AutoHeckeOp(P,N);});
  vector<matop> ops = TPlist;
  // ops.insert(ops.end(), TPlist.begin(), TPlist.end());
  vector<vector<int>> lincombs = all_linear_combinations(ops.size(), maxc);
  if (verbose)
    {
      cout << "Trying linear combinations with coefficients up to "<<maxc
           <<" of " << ops.size() << " operators";
      if (verbose>1)
        {
          cout << " (";
          for (auto T: ops)
            cout << " " << T.name();
          cout << ")";
        }
      cout << endl;
    }
  gmatop T_op;
  ZZX f;
  for (auto lc: lincombs)
    {
      vector<scalar> ilc(lc.size());
      std::transform(lc.begin(), lc.end(), ilc.begin(), [](int c){return scalar(c);});
      T_op = gmatop(ops, ilc);
      T_name = T_op.name();
      if (verbose)
        {
          cout << "Trying "<<lc<<": "<<T_name<<"..."<<flush;
        }
#ifdef USE_OLD_SPACES
      split_ok = valid_splitting_combo(Plist, ilc, T_op, triv_char_only, f);
#else
      split_ok = test_splitting_operator(N, T_op, H1->modulus, verbose>1);
#endif
      if (split_ok)
        {
          if (verbose)
            cout<<"OK!"<<endl;
          break;
        }
      if (verbose)
        cout << " no good, continuing..." << endl;
    }

  if (split_ok)
    {
      if (verbose)
        cout << " OK: using operator " << T_name << " to split off newforms" << endl;
      T_mat = heckeop(T_op, 0, 1); // not cuspidal,  dual
      if (verbose)
        cout << " Getting new cuspidal poly for " << T_name << " from cache" << endl;
      f = get_new_poly(N, T_op, 1, triv_char_only, H1->modulus); // cuspidal=1, triv_char=0 (cached)
      if (verbose)
        cout << "  New cuspidal poly for " << T_name << " from cache is " << str(f) << endl;
    }
  else
    return;

  factors.clear();
  if (verbose)
    {
      cout << " New cuspidal Hecke polynomial for operator " << T_name
           <<" is "<<str(f)<<endl;
    }
  NTL::vec_ZZX NTL_factors= SFFactor(f);
  ::sort(NTL_factors.begin(), NTL_factors.end(), poly_cmp);
  int nfactors = NTL_factors.length();
  if (verbose)
    cout<<"Irreducible factors:"<<endl;
  for(int i=0; i<nfactors; i++)
    {
      ZZX fi = NTL_factors[i];
      if (verbose)
        cout<<(i+1)<<":\t"<<str(fi)<<"\t(degree "<<deg(fi)<<")"<<endl;
      factors.push_back(fi);
    }
  return;
}

FieldMQElement Newform::compute_one_principal_eig(int i, const matop& T, int store, int verbose)
{
  string Tname = T.name();
  if (verbose)
    cout << "Computing eigenvalue of " << Tname << "..." << flush;
  FieldMQElement a(eig(T), *HFrel);
  if (store)
    eigmap[{i,Tname}] = a;
  if (verbose)
    cout << ":\t" << a << endl;
  return a;
}

// Fill dict eigmap of eigenvalues of first ntp principal operators
void Newform::compute_principal_eigs(int nap, int verbose)
{
  int nop = 0; // used to index the dict
  int ip = 0;  // counts the primes used
  for ( auto& P : Quadprimes::list)
    {
      ip++;
      nop++;
      if (ip>nap)
        break;
      if (P.divides(N))
        continue;
      compute_one_principal_eig(nop, AutoHeckeOp(P, N), /* store */ 1, verbose);
      int jp = 0;
      for ( auto& Q : Quadprimes::list)
        {
          if (Q.divides(N) || (P==Q))
            continue;
          jp++;
          if (jp>=ip)
            break;
          // Compute an eigenvalue for P*Q if that has square class
          Qideal PQ  = P*Q;
          if (!(PQ.has_square_class()))
            continue;
          nop++;
          if (PQ.is_principal())
            compute_one_principal_eig(nop, HeckePQOp(P, Q, N), 1, verbose);
          else
            {
              Qideal A = PQ.sqrt_coprime_to(N);
              compute_one_principal_eig(nop, HeckePQChiOp(P, Q, A, N), 1, verbose);
            }
        }
    } // end of prime loop
}

// store transformed aP values in abs and int_coords dicts (first
// time, when Hecke order not yet known).  This can only be done
// *after* we have computed them as FieldMQElements, as only after
// that do we know the full Hecke field.
void Newform::store_aP_data()
{
  int verbose = nsp->verbose;
  // First pass: embed relative aP into HFabs , store in aPmap_abs, and
  // expand Hecke order if necessary
  for (auto x : aPmap)
    {
      Quadprime P = x.first;
      FieldMQElement aP = x.second;
      FieldElement aP_abs = embed_eigenvalue(aP, abs_emb, im_gens);
      aPmap_abs[P] = aP_abs;
      // extend Hecke order if necessary:
      if (abs_deg==1)
        continue;
      if (HO.contains(aP_abs))
        continue;
      if (verbose)
        cout << "a_P not in current Hecke order (denominator " << HO.denom(aP_abs)
             << "), extending..." << endl;
      ZZ rel_index = HO.extend_by_one(aP_abs, 0); // 0: no need to check that aP_abs is integral
      if (verbose)
        {
          cout << "Hecke order grows by index " << rel_index << endl;
          if (verbose>1)
            {
              cout << "New basis is\n";
              for (auto b: HO.get_basis()) cout << b << " = " << b.coords() << endl;
            }
        }
    }
  if (abs_deg==1)
    return;

  if (verbose) cout << "absolute aP computed, now LLL-reducing Hecke order..." << flush;
  // Get list of ap
  vector<FieldElement> aplist(aPmap_abs.size());
  std::transform(aPmap_abs.begin(), aPmap_abs.end(), aplist.begin(),
                 [](const auto& pap){return pap.second;});
  HO.LLL_reduce(aplist);
  if (verbose)
    cout << "done.\n"
         << "computing and storing reduced integral coords of aP..." << flush;;

  // Second pass: compute and store integral coords in reduced Hecke order:

  for (auto x : aPmap_abs)
    aPmap_int_coords[x.first] = HO.integral_coords(x.second);

  if (verbose) cout << "done." << endl;
}

// transform and store aP values in the abs and int dicts (after
// reading from file, so Hecke order is known):
void Newform::restore_aP_data()
{
  // embed relative aP into HFabs, store in aPmap_abs, and store Hecke
  // order integral coords in aPmap_int_coords
  for (auto x : aPmap)
    {
      Quadprime P = x.first;
      FieldElement aP_abs = embed_eigenvalue(x.second, abs_emb, im_gens);
      aPmap_abs[P] = aP_abs;
      aPmap_int_coords[P] = HO.integral_coords(aP_abs);
    }
}

// Fill aPmap, dict of eigenvalues of first ntp good primes
void Newform::compute_eigs(int ntp, int verbose)
{
  if (triv_char)
    {
      compute_eigs_triv_char(ntp, verbose); // a(P) for good P
      compute_AL_eigs(ntp, verbose);        // e(Q) and a(Q) for bad Q
    }
  else
    {
      if (is_C4())
        {
          compute_eigs_C4(ntp, verbose);      // a(P) for good P
          compute_AL_eigs(ntp, verbose);        // no e(Q) but sets  a(Q)=0 for bad Q
        }
      else
        compute_principal_eigs(ntp, verbose);
    }
  if (Quad::class_group_2_rank)
    {
      HFabs = new Field();
      string var = F->get_var() + string("1");
      abs_emb = HFrel->absolute_field_embedding(im_gens, var, *HFabs, 1); // reduce=1
      abs_deg = HFabs->degree();
    }
  else // F = HFabs and abs_emb = identity
    {
      HFabs = F; // same pointer
      abs_emb = FieldIso(*F);
      abs_deg = d;
    }
  if (verbose && Quad::class_group_2_rank)
    {
      cout << "absolute embedding:\n" << abs_emb << endl
           << "absolute full Hecke field:\n" << *HFabs << endl <<endl;
    }

  ZZ bound(0);
  if (d>POLREDABS_DEGREE_UPPER_BOUND) bound = ZZ(100000000);
  HO = MaximalOrder(HFabs, bound); // initialise with maximal order (or approximation)
  if (d>1 && verbose)
    {
      cout << "Hecke order initialised to " << HO << endl;
      ZZ ind = HO.get_order_index();
      if (!is_one(ind))
        cout << "(which contains the equation order with index " << ind << ")" << endl;
    }

  store_aP_data(); // stores abs embeddings and integral coords

  check_base_change();
  if (triv_char) // must be done after HFabs is computed
    compute_coefficients(ntp, verbose);   // a(M) and traces for N(M)<=max N(P)
}

// Fill dict aPmap of eigenvalues of first ntp good primes, class group C4 only
void Newform::compute_eigs_C4(int ntp, int verbose)
{
  // If the character (restricted to Cl[2]) is trivial we take chi=1
  // and use the general code:
  if (triv_char)
    {
      compute_eigs_triv_char(ntp, verbose);
      return;
    }

  FieldElement b(*F), b1(*F);

  // add -1 to the generators of F^*/(F*)^2 (b1=1 but is ignored)
  int j = HFrel->get_index((*F)(-1),b1,1); // -1 = elements[1]*b1^2
  assert (j==1);

  // Otherwise the character (restricted to Cl[2]) is non-trivial so
  // is quartic. We pick a generator c of the class group and take
  // chi(c)=+i.  The ideal classes are labelled 0,1,2,3 with 0 for
  // principal but the order varies:
  vector<int> C4C = C4classes();
  int ic1 = C4C[1], ic2 = C4C[2], ic3 = C4C[3];
  FieldMQElement eig_1(FieldElement(*F,ZZ(1)), *HFrel);
  FieldMQElement eig_i(FieldElement(*F,ZZ(1)), *HFrel, 1);
  vector<FieldMQElement> chi(4, eig_1), chi_inv(4, eig_1);
  chi[ic1] = chi_inv[ic3] = eig_i;
  chi[ic2] = chi_inv[ic2] = -eig_1;
  chi[ic3] = chi_inv[ic1] = -eig_i;
  // so chi(A) = chi[cA]  and 1/chi(A) = chi_inv[cA] where cA = ideal_class(A)

  // We will store a prime P0 in class c or c^3 with nonzero aP0 and
  // set this flag to 1:
  Quadprime P0;
  FieldMQElement aP0, aP0_inverse;
  int cP0 = -1; // to avoid a compiler warning about not being set
  int P0_set = 0;

  int ip = 0;  // counts the primes used (including bad primes which are skipped here)
  maxP = INT(0);
  for ( auto& P : Quadprimes::list)
    {
      ip++;
      if (ip>ntp)
        break;
      if (P.divides(N))
        continue; // we compute AL eigs separately, later
      maxP = max(maxP, P.norm());
      int cP = P.ideal_class();
      string Pname = prime_label(P);
      if (cP==0) // P principal, compute T(P) directly
        {
          matop T = HeckePOp(P, N);
          aPmap[P] = compute_one_principal_eig(ip, T, 1, verbose);
          continue;
        }
      if (cP==ic2) // P in class c^2, compute T(P)*T(A,A) where [A]=c or c^3
        {
          Qideal A = P.sqrt_coprime_to(N);
          int cA = A.ideal_class(); // c or c^3
          assert ((cA==ic1) || (cA==ic3));
          matop T = HeckePChiOp(P, A, N);
          FieldMQElement aPchiP = compute_one_principal_eig(ip, T, 1, verbose);
          FieldMQElement aP = aPchiP * chi_inv[cA];
          if (verbose)
            cout << " a("<<P<<") = " << aP << endl;
          aPmap[P] = aP;
          continue;
        }
      // Now P is in class c or c^3
      if (verbose>1)
        cout << "P = " << P << ", chi(P) = " << chi[cP] << endl;

      if (P0_set)
        {
          // If P and P0 are in opposite classes it is simpler: compute a(P*P0), then set a(P)=a(P*P0)/aP0
          if (cP!=cP0) // then P*P0 is principal
            {
              matop T = HeckePQOp(P, P0, N);
              FieldMQElement aPaP0 = compute_one_principal_eig(ip, T, 1, verbose);
              FieldMQElement aP = aPaP0 * aP0_inverse;
              assert (aP*aP0==aPaP0);
              if (verbose)
                {
                  if (verbose>1)
                    cout << "a("<<P<<") = a("<<P<<"*"<<P0<<")/a("<<P0<<") = "<<aPaP0<<"/"<<aP0<<" = "<<aP<<endl;
                  else
                    cout << " a("<<P<<") = " << aP << endl;
                }
              aPmap[P] = aP;
              continue;
            }
          // Now P and P0 have the same class (c or c^3) so we compute
          // T(P*P0)*T(P0,P0) and divide the eigenvalue by aP0 and
          // chi(P0):
          Qideal B = P0*P; // so B is square-free and of square class
          Qideal C = B.sqrt_coprime_to(N); // so B*C^2 = P0*P*C^2 is principal
          matop T = HeckeBChiOp(B, C, N);
          FieldMQElement aPaP0chiC = compute_one_principal_eig(ip, T, 1, verbose);
          FieldMQElement aP = aPaP0chiC*aP0_inverse * chi_inv[C.ideal_class()];
          aPmap[P] = aP;
          continue;
        }
      // Now P is the first prime in one of these classes. We compute
      // T(P)*T(P,P) to find a(P)^2, pick a square root (if nonzero),
      // store the P in P0, aP in aP0, and set the flag.

      FieldElement p((*F)(to_ZZ(P.norm())));
      matop T =  HeckeP2ChiOp(P, P, N);
      FieldElement a = compute_one_principal_eig(ip, T, 1, verbose).base();
      if (verbose>1)
        cout << "a(P^2)*chi(P) = " << a << endl;
      // The following uses chi(P)^2=-1
      FieldMQElement aP_2 = FieldMQElement(p-a, *HFrel) * chi[cP]; // a(P)^2
      if (verbose>1)
        {
          FieldMQElement aP2chiP(a, *HFrel);
          FieldMQElement a_P2 = aP2chiP * chi_inv[cP]; // a(P^2)
          cout << "a(P^2) = " << a_P2 << endl;
          cout << "a(P)^2 = " << aP_2 << endl;
        }
      b = aP_2.base() * ZZ(2);
      if (b.is_zero())
        {
          if (verbose)
            cout << "a(" <<P<<") = 0"<<endl;
          aPmap[P] = aP_2;
          continue; // without setting the flag
        }

      // Now a(P)   = (1/2) * sqrt(b) * (1+i).
      // We adjoin sqrt(b) to F(HFrel) if necessary.

      // Case (1) If b=b1^2 with b1 in F then a(P) = (b1/2)*(1+i).

      // Case (2) If b=-b1^2 with b1 in F then a(P) = (b1/2)*i*(1+i) =
      // (-b1/2)*(1-i).

      // Case (3) In general, b=b1^2*r and a(P) =
      // (b1/2)*sqrt(r)*(1+i), where r may be a new generator.

      j = HFrel->get_index(b,b1,1);      // +b = elements[j]*b1^2
      // All cases are covered by the following: if j is odd then
      // elements[j] involves i=sqrt(-1), so we: replace j by j-1,
      // negate b1, and use factor 1-i instead of 1+i
      b1 = b1/ZZ(2);
      int xf = 1;
      if (j&1) // absorb factor i into (1+i) factor: i*(1+i)=-(1-i)
        {
          b1 = -b1;
          xf = -1;
          j -= 1;
        }
      FieldMQElement aP(b1, *HFrel, j, xf);
      aPmap[P] = aP;
      if (verbose)
        cout << "a(" <<P<<") = "<<aP<<endl;

      // Store P and aP and set the flag:
      P0 = P;
      aP0 = aP;
      aP0_inverse = aP.inverse();
      cP0 = cP;
      P0_set = 1;
      if (verbose)
        cout << "Stored eigenvalue " << aP0 << " with inverse " << aP0_inverse << " for prime " << P0 << endl;
    } // end of loop over P

  if (P0_set)
    self_twist_flag = 0;
  else
    {
      if (verbose)
        cout << "All primes in the nontrivial genus class have eigenvalue 0.\n"
             << "Flagging this newform as having self-twist.\n";
      self_twist_flag = +1;
      CMD = possible_self_twists[0];
    }

  if (verbose)
    {
      cout << "The full Hecke field is k_f(i";
      if (HFrel->rank()>1)
        cout << ", sqrt("<<HFrel->gen(1)<<")";
      cout << ")" << endl;
    }
}

// Fill aPmap, dict of eigenvalues of good primes in the first ntp primes
void Newform::compute_eigs_triv_char(int ntp, int verbose)
{
  if (!triv_char)
    return;
  int nap = 0;
  maxP = INT(0);
  auto pr = Quadprimes::list.begin();
  while((pr!=Quadprimes::list.end()) && (nap<ntp))
    {
      Quadprime P = *pr++;
      nap++;
      if (P.divides(N))
        continue; // compute AL eigs separately, later
      maxP = max(maxP, P.norm());
      long c = P.genus_class(1); // 1 means reduce mod Quad::class_group_2_rank
      if (c==0) // P has trivial genus class
        {
          FieldMQElement aP = compute_one_principal_eig(nap, AutoHeckeOp(P, N), 1, verbose);
          aPmap[P] = aP;
          if (verbose)
            cout<<" -- P="<<P<<" has trivial genus class, aP = " << aP << endl;
          if (aP.is_zero())
            genus_class_trivial_counter[c] +=1;
          continue;
        }

      // Now P does not have square class, its genus class is c>0
      // See if we already have an eigenvalue for this genus class

      if (verbose)
        cout<<" -- P="<<P<<" has genus class "<<c<<", genus_classes covered so far: "<<genus_classes_nonzero<<endl;
      auto ci = std::find(genus_classes_nonzero.begin(), genus_classes_nonzero.end(), c);
      if (ci != genus_classes_nonzero.end()) // P is in a known genus class
        {
          int i = ci - genus_classes_nonzero.begin();
          Qideal A = genus_class_ideals[i];
          Qideal B = A*P; // so B is square-free and of square class
          FieldMQElement gc_aP = genus_class_aP[i];
          // cout << "i (index of "<<c<<" in genus_classes_nonzero) = " << i << endl;
          // cout << "genus_class_ideals[i] = " << A << endl;
          // cout << "genus_class_aP[i] = " << gc_aP << endl;
          FieldMQElement aP;
          if (verbose)
            cout << " -- computing T("<<P<<") using T("<<label(B)<<") = T(P)*T(A) with A = "
                 <<label(A)<<endl;
          if (B.is_principal())         // compute T(B)
            {
              aP = compute_one_principal_eig(nap, HeckeBOp(B, N), 1, verbose);
              if (aP.is_zero())
                {
                  if (verbose)
                    cout << "a(P*A) = 0 so a(P) = 0" << endl;
                }
              else
                {
                  if (verbose)
                    cout << "P*A has eigenvalue " << aP
                         << "; dividing by " << gc_aP << flush;
                  aP = aP/gc_aP;
                  if (verbose)
                    cout << " gives " << aP << endl;
                }
            }
          else                          // compute T(B)*T(C,C)
            {
              Qideal C = B.sqrt_coprime_to(N); // so A*P*C^2 is principal
              aP = compute_one_principal_eig(nap, HeckeBChiOp(B,C, N), 1, verbose);
              if (aP.is_zero())
                {
                  if (verbose)
                    cout << "a(P*A)chi(C) = 0 so a(P) = 0" << endl;
                }
              else
                {
                  if (verbose)
                    cout << "P*A has eigenvalue " << aP
                         << "; dividing by " << gc_aP << flush;
                  aP = aP/gc_aP;
                  if (verbose)
                    cout << " gives " << aP << endl;
                }
            }
          aPmap[P] = aP;
          // See whether P is a better genus class rep than the one we have:
          if ((P.norm()<A.norm()) && (!aP.is_zero()))
            {
              genus_class_ideals[i] = P;
              genus_class_aP[i] = aP;
            }
          continue;
        }

      // Now we have a new genus class, compute a_{P}^2 unless we
      // already have at least genus_class_triviality_bound zeros in
      // this class and the level admits nontrivial self twists.  NB 5
      // is not enough for field 299, level 100.2
      if (verbose)
        cout << " -- P=" <<P<<" has genus class "<<c<<", genus_class_trivial_counter = "<<genus_class_trivial_counter<<endl;
      FieldMQElement aP((*F)(0), *HFrel);

      if ((possible_self_twists.size()>0) && (genus_class_trivial_counter[c] >= genus_class_triviality_bound))
        {
          if (verbose)
            cout << " -- P = " <<P<<": genus class "<<c<<" has "<<genus_class_trivial_counter[c]
                 <<" zero eigenvalues, so assuming self-twist, and taking aP=0"<<endl;
          aPmap[P] = aP;
          continue;
        }

      if (verbose)
        cout << " -- P="<<P<<": computing T(P^2) to get a(P^2) and hence a(P)^2" << endl;
      Qideal P2 = P*P;
      FieldElement aP2; // not a FieldMQElement yet as we'll be adding N(P)
      if (P2.is_principal())  // compute T(P^2)
        {
          aP2 = compute_one_principal_eig(nap, HeckeP2Op(P, N), 1, verbose).base();
        }
      else // T(P^2)*T(A,A) with (A*P)^2 principal
        {
          Qideal A = P.equivalent_mod_2_coprime_to(N, 1);
          aP2 = compute_one_principal_eig(nap, HeckeP2ChiOp(P,A, N), 1, verbose).base();
        }
      // Now aP2 is the eigenvalue of T(P^2)
      if (verbose)
        cout << " -- a(P^2) = " << aP2 << endl;
      ZZ normP(I2long(P.norm())); // stupid conversion from INT to ZZ
      aP2 += normP;
      // Now aP2 is the eigenvalue of T(P)^2
      if (verbose)
        cout << " -- a(P)^2 = " << aP2 << endl;

      // Check if this eigenvalue is 0
      if (aP2.is_zero())
        {
          aPmap[P] = aP; // aP is still 0
          genus_class_trivial_counter[c] +=1;
          if (verbose)
            cout << " -- genus_class_trivial_counter for class "<<c
                 <<" is now "<<genus_class_trivial_counter[c]<<endl;
          continue;
        }

      // Look up the square class of aP2 in HFrel to see if we need to extend the field
      int old_order = HFrel->order();
      FieldElement s;
      int j = HFrel->get_index(aP2, s, 1); // update HFrel if necessary
      int Hecke_field_extended = j>=old_order;
      if (verbose)
        {
          cout<<" -- P="<<P<<", a(P)^2 = "<<aP2<<" is in square class #"<<j;
          if (Hecke_field_extended)
            cout<<" (new class, rank mod squares is now " << HFrel->rank() << ")";
          cout << endl;
        }
      aPmap[P] = aP = FieldMQElement(s, *HFrel, j);
      if (verbose)
        {
          cout << " -- taking a(P) = " << aP << endl;
          cout << "HFrel is now " << HFrel->str() << endl;
        }

      // If this new genus class did not require an extension of the
      // Hecke field, record that in genus_classes_no_ext, doubling
      // the size of that subgroup by appending the binary sum of each
      // element and c

      if (!Hecke_field_extended)
        {
          long oldsize = genus_classes_no_ext.size();
          if (verbose)
            cout << "Doubling the size of genus_classes_no_ext from " << oldsize
                 << " to " << 2*oldsize << endl;
          genus_classes_no_ext.resize(2*oldsize);
          genus_class_no_ext_ideals.resize(2*oldsize);
          for (int i = 0; i<oldsize; i++)
            {
              genus_classes_no_ext[oldsize+i] = genus_classes_no_ext[i]^c;
              genus_class_no_ext_ideals[oldsize+i] = genus_class_no_ext_ideals[i]*P;
            }
        }

      // update genus_classes_nonzero (append binary sum of each and c)
      // update genus_class_ideals (append product of each and P)
      // update genus_class_aP (append product of each and aP)
      long oldsize = genus_classes_nonzero.size();
      if (verbose)
        {
          cout<<" -- doubling number of genus classes covered by P with nonzero aP from "<<oldsize
              <<" to "<<2*oldsize<<" using P="<<P<<", aP="<<aP<<endl;
          cout << "Before, genus_classes_nonzero = " << genus_classes_nonzero <<endl;
          cout << "Before, genus_class_ideals = " << genus_class_ideals <<endl;
          cout << "Before, genus_class_aP = " << genus_class_aP <<endl;
        }
      genus_classes_nonzero.resize(2*oldsize);
      genus_class_ideals.resize(2*oldsize);
      genus_class_aP.resize(2*oldsize);
      genus_class_trivial_counter[c] = 0;
      for (int i = 0; i<oldsize; i++)
        {
          genus_classes_nonzero[oldsize+i] = genus_classes_nonzero[i]^c;
          genus_class_ideals[oldsize+i]    = genus_class_ideals[i]*P;
          genus_class_aP[oldsize+i]        = genus_class_aP[i]*aP;
        }
      if (verbose)
        {
          cout << "After,  genus_classes_nonzero = " << genus_classes_nonzero <<endl;
          cout << "After,  genus_class_ideals = " << genus_class_ideals <<endl;
          cout << "After,  genus_class_aP = " << genus_class_aP <<endl;
        }
      if (genus_classes_nonzero.size() == genus_class_trivial_counter.size())
        {
          if (self_twist_flag!=0) // otherwise we already know it is not self-twist
            {
              self_twist_flag = 0;
              if (verbose)
                cout << "All genus classes now have a nonzero eigenvalue, so this form is *not* self-twist" << endl;
            }
        }
      else
        {
          // we can possibly eliminate some of possible_self_twists now,
          // namely those whose characters chi have chi(P)=-1, since such
          // a newform would have to have aP=0:
          int n_before = possible_self_twists.size();
          // We can now eliminate any self-twist discriminants D
          // such that P.genus_character(D)=-1
          possible_self_twists.erase(std::remove_if(possible_self_twists.begin(),
                                                    possible_self_twists.end(),
                                                    [&P](INT D) { return P.genus_character(D)==-1;}),
                                     possible_self_twists.end());
          int n_after = possible_self_twists.size();
          if ((n_before>n_after) && (verbose))
            cout<<" - after erasing "<<(n_before-n_after)
                <<" possible self-twist discriminants, these remain: "<<possible_self_twists << endl;
        }
    } // end of primes loop

  // Report on possible self-twist, if not all the genus classes have
  // a nonzero eigenvalue:

  int n2r = Quad::class_group_2_rank;
  unsigned int ngenera = 1<<n2r;

  if (self_twist_flag == -1)
    {
      if (verbose)
        cout << "Only " << genus_classes_nonzero.size() << " out of " << ngenera
             << " genus classes have non-zero eigenvalues!\n"
             << "Flagging this newform as having self-twist.\n";
      int nst = possible_self_twists.size();
      if (nst==0)
        cout << "*** problem! all possible unramified self-twist discriminants have been eliminiated!" << endl;
      else if (nst==1)
        {
          CMD = possible_self_twists[0];
          if (verbose)
            cout << "Self-twist discriminant is " << CMD << endl;
        }
      else
        if (verbose)
          cout << "*** Self-twist discriminant is one of " << possible_self_twists << endl;
      self_twist_flag = +1;
      CMD = possible_self_twists[0]; // NB needs code to detect which
                                     // one if more than one, but this
                                     // is OK for C4 class group
    }

  // Report on how many genus classes have eigenvalues in the
  // principal Hecke field

  unsigned int ngenera2 = ngenera;
  if (!CMD.is_zero())
    ngenera2 = ngenera/2;

  if (verbose && n2r)
    {
      cout << "Out of " << ngenera << " genus classes, ";
      if (!CMD.is_zero())
        cout << "of which " << ngenera2 << " have nonzero aP, ";
      cout << genus_classes_no_ext.size()
           << " have eigenvalues in the principal Hecke field." << endl;
      cout << "These classes are " << genus_classes_no_ext
           << ", with ideals       " << genus_class_no_ext_ideals << endl;
      cout << "This means that the number of unramified quadratic twists of this newform is "
           << genus_classes_no_ext.size() << endl;
    }
  if (ngenera2 != genus_classes_no_ext.size() * HFrel->order())
    {
      cerr << "ngenera = " << ngenera << endl;
      cerr << "ngenera2 = " << ngenera << endl;
      cerr << "HFrel->order() = " << HFrel->order() << endl;
      cerr << "genus_classes_no_ext = " << genus_classes_no_ext << endl;
    }
  assert (ngenera2 == genus_classes_no_ext.size() * HFrel->order());

  set_unramified_twist_discriminants(); // fill the unramified_twist_discriminants listl
} // end of compute_eigs_triv_char

// Fill dict eQmap *after* aPmap, and set sfe, ONLY in triv_char case
void Newform::compute_AL_eigs(int ntp, int verbose)
{
  // Compute AL-eigs to fill map<Quadprime, FieldMQElement> eQmap and also
  // the entries in aPmap indexed by bad primes.

  FieldMQElement zero((*F)(0), *HFrel);

  if (!triv_char)  // we don't deal with pseudo-eigenvalues, but still want to set aP for bad P.  For now we just set it to 0
    {
      for (auto Q: nsp->badprimes)
        {
          if (Q.norm() <= maxP)
            aPmap[Q] = zero;
        }
      return;
    }

  if (aPmap.empty())
    compute_eigs(ntp, verbose);

  // Except in the trivial char case or if all Q^e|N are principal,
  // this requires aPmap to be filled with a nonzero eigenvalue for
  // primes P in each class inverse to each [Q^e].

  sfe = -1; // since the sign is *minus* the product of the AL eigs

  if (nsp->badprimes.empty())  // nothing to do
    return;

  if (verbose)
    cout << "Computing W(Q) eigenvalues for Q in " << nsp->badprimes << endl;

  for (auto Q: nsp->badprimes)
    {
      if (verbose)
        cout << "Computing W(Q) eigenvalue for Q = " << Q << endl;
      int e = val(Q,N);
      assert (e>0);
      Qideal Qe = Q;
      for (int i=1; i<e; i++)
        Qe*=Q;

      int eQ;

      if (Qe.is_principal()) // direct computation
        {
          eQ = eps(AtkinLehnerQOp(Q,N));
          if (verbose)
            cout << "Direct computation gives eigenvalue " << eQ << endl;
        }
      else
        {
          if (Qe.has_square_class())
            {
              Qideal A = Qe.sqrt_coprime_to(N);
              eQ = eps(AtkinLehnerQChiOp(Q,A,N));
              if (verbose)
                cout << "Indirect computation gives eigenvalue " << eQ << endl;
            }
          else
            {
              Quadprime P;
              FieldMQElement aP = zero;
              eQ = 0; // 0 as place-holder

              // Use W(Q)*T(P) where P*Q is principal and a(P) is nonzero
              for (auto Pi: Quadprimes::list)
                {
                  if (Pi.divides(N))
                    continue;
                  if (!(Pi*Qe).is_principal())
                    continue;
                  auto it = aPmap.find(Pi);
                  if (it==aPmap.end())
                    continue;
                  P = Pi;
                  aP = it->second;   // = aPmap[P];
                  if (!aP.is_zero()) // found a good P with aP nonzero
                    {
                      if (verbose)
                        cout << "Indirect computation using T(P)W(Q) with P="<<P<<", aP = " << aP << endl;
                      FieldMQElement aPeQ(eig(HeckePALQOp(P, Q, N)), *HFrel);
                      eQ = (aPeQ==aP? 1 : -1);
                      break;
                    }
                } // end of loop over P
              if (eQ==0) // then we never found a good P with aP known and nonzero
                cout << "Unable to compute W("<<Q<<"), need to compute more aP" << endl;
            }
        }
      // Store the AL eigenvalue in eQmap and update sfe:
      eQmap[Q] = eQ;
      sfe *= eQ;

      // aQ is minus the AL eigenvalue if Q||N else 0
      if (Q.norm() <= maxP)
        aPmap[Q] = (e>1? zero: FieldMQElement((*F)(-eQ), *HFrel));

    } // end of loop over bad primes Q
} // end of Newform::compute_AL_eigs()

// compact output of one newform (to match output of 1D newforms as in newforms.cc)
string Newform::one_line() const
{
  string idlabel = nsp->level_label,  idgens = gens_string(nsp->N), flabel = field_label();
  ostringstream line;

  line << flabel << " "             // field label
       << idlabel << " "            // level label
       << lab << " "                // newform label suffix
       << idgens                    // level ideal gens
       << " 2 "                     // weight
       << base_change_code() << " " // base-change code
       << CMD << " "                // CM code (only detects unramified at present)
       << sfe << " "                // sign of functional equation
       << "? ";                     // L/P, not yet computed

  // Atkin-Lehner eigenvalues (comma-separated list of +1 or -1)

  int first = 1;
  line << "[";
  for (auto x: eQmap)
    {
      if (!first) line <<  ",";
      first = 0;
      line << x.second;
    }
  line << "] ";

  // Polynomial defining absolute Hecke field (list of coeffs, [0,1]' for Q)

  line << abs_deg << " ";

  if (abs_deg==1)
    line << "[0,1] ";
  else
    vec_out(line, coeffs(HFabs->poly()), 0, "[", "] ", ",");

  // aP eigenvalues (comma-separated list of coeffs w.r.t. power basis of field)

  first = 1;
  line << "[";     // comma-separated list of aP eigenvalues
  for (auto x: aPmap_abs)
    {
      if (!first) line <<  ",";
      first = 0;
      if (abs_deg==1)
        line << x.second;
      else
        {
          const auto& aPc = x.second.coords();
          vec_out(line, aPc.get_numerator().get_entries(), 0, "[", "]", ",");
          const auto& aPd = aPc.get_denom();
          if (aPd>1) line << "/" << aPd;
        }
    }
  line << "] ";

  // Hecke order matrix of corrds of power basis (comma-separated list of comma separated lists)

  transpose(HO.get_pcm()).output_flat(line);

  // aP eigenvalues (comma-separated list of coeffs w.r.t. order basis)

  first = 1;
  line << " [";     // comma-separated list of aP eigenvalues
  for (auto x: aPmap_int_coords)
    {
      if (!first) line <<  ",";
      first = 0;
      if (abs_deg==1)
        line << x.second[1];
      else
        {
          vec_out(line, x.second.get_entries(), 0, "[", "]", ",");
        }
    }
  line << "]";     // comma-separated list of aP eigenvalues

  return line.str();
}

// output basis for the Principal Hecke field and character of one newform
// If full, also output multiplicative basis for the full Hecke field
// Optionally aP and AL (if trivial char) data too
// Optionally traces too
// Optionally principal eigs too
void Newform::display(int aP, int AL, int principal_eigs, int traces) const
{
  cout << "Newform #" << index << " (" << long_label() << ")" << endl;
  // Information about the character:

  int n2r = Quad::class_group_2_rank;
  if (n2r>0)
    {
      if (n2r==1)
        cout << " - Genus character value: " <<  (epsvec[0]>0? "+1 (trivial)": "-1");
      else
        {
          cout << " - Genus character values: " <<  epsvec;
          if (triv_char)
            cout << " (trivial)";
        }
      cout <<endl;
    }

  // Information about the dimension (degree of principal Hecke field):

  cout << " - Dimension: "<<d<<endl;

  // Information about base-change:

  if (bct==-1)
    {
      cout << " - Newform's base-change status not determined" << endl;
    }
  else
    {
      if (bc==1)
        cout << " - Newform is base-change" << endl;
      else if (bct==1)
        cout << " - Newform is twisted base-change but not base-change" << endl;
      else if (bct==0)
        cout << " - Newform is not base-change or twisted base-change" << endl;
      else
        {
          if (N.is_Galois_stable())
            cout << " - Newform's base-change status not determined" << endl;
          else
            cout << " - Newform is not base-change" << endl;
        }
    }

  // Information about unramified self-twist:

  if ((n2r>0) && (self_twist_flag!=-1))
    {
      if (self_twist_flag==0)
        cout << " - Newform is not unramified self-twist" << endl;
      else
        {
          if (CMD.is_zero())
            cout << " - Newform appears to be unramified self-twist, but discriminant not determined" << endl;
          else
            cout << " - Newform is unramified self-twist by discriminant "<< CMD << endl;
        }
    }

  // Information about sign of functional equation:

  if (sfe!=0)
    {
      cout << " - Sign of functional equation = " << (sfe>0? "+1" : "-1") << endl;
    }


  // Information about Hecke field(s):

  if (n2r>0)
    cout << " - Principal Hecke field k_f = ";
  else
    cout << " - Hecke field k_f = ";
  cout << *F << endl;
  if (n2r>0) // display full Hecke field
    {
      int FisCM = HFrel->is_complex();
      int r = HFrel->rank();
      if (triv_char)
        {
          if (r==0)
            cout << " - Full Hecke field is the same as the Principal Hecke field" << endl;
          else
            {
              // If the base field is Q we output something like
              // "Q(sqrt(2), sqrt(5))", otherwise something like
              // "k_f(sqrt(r1), sqrt(r2)) where r1 = ..., r2 = ...".
              cout << " - Full Hecke field k_F = "
                   << (d==1? "Q" : "k_f")
                   << "(";
              for (int i=0; i<r; i++)
                {
                  if (i) cout << ", ";
                  cout << "sqrt(";
                  if (d==1)
                    cout << HFrel->gen(i);
                  else
                    cout << "r" << (i+1);
                  cout << ")";
                }
              cout << ")";
              if (d!=1)
                {
                  cout << " where ";
                  for (int i=0; i<r; i++)
                    {
                      if (i) cout << ", ";
                      cout << "r" << (i+1) << " = " << HFrel->gen(i);
                    }
                }
              cout << endl;
              cout << "                        = " << *HFabs <<endl;
              if (d!=1)
                {
                  cout << "        [where " << F->gen() << " = " << abs_emb(F->gen());
                  for (int i=0; i<r; i++)
                    {
                      if (FisCM && i==0)
                        cout << ", i = " << im_gens[i];
                      else
                        cout << ", sqrt(r" << (i+1) << ") = " << im_gens[i];
                    }
                  cout << "]" << endl;
                }
            }
        } // end of trivial char case
      else // special case code for C4 class group
        {
          if (is_C4())
            {
              cout << " - Full Hecke field k_F = "
                   << (d==1? "Q" : "k_f")
                   << "(i";
              if (HFrel->rank()>1)
                cout << ", sqrt(r2)), where r2 = " << HFrel->gen(1);
              else
                cout << ")";
              cout << endl;
              if (nsp->verbose>1)
                cout << *HFrel << endl;
              cout << "                        = " << *HFabs <<endl;
              if (d!=1)
                {
                  cout << "        [where " << F->gen() << " = " << abs_emb(F->gen());
                  for (int i=0; i<r; i++)
                    {
                      if (FisCM && i==0)
                        cout << ", i = " << im_gens[i];
                      else
                        cout << ", sqrt(r" << (i+1) << ") = " << im_gens[i];
                    }
                  cout << "]" << endl;
                }
            }
          else
            {
              cout << " - Full Hecke field not determined except for trivial character or class group C4" << endl;
            }
        } // end of non-trivial char case
    }
  // Display Hecke order
  ZZ ind = (abs_deg==1? ZZ(1) : HO.get_order_index());
  int is_eqn_order = HO.is_equation_order(); // not just index=1: basis must be standard
  FieldElement gen = HFabs->gen();
  // cout << "abs_deg = " <<abs_deg << endl;
  // cout << "is_eqn_order = " << is_eqn_order << endl;
  if (abs_deg>1)
    {
      if (is_eqn_order)
        {
          cout << " - Hecke order is equation order Z[" << gen <<"] with standard basis.";
        }
      else
        {
          if (is_one(ind))
            cout << " - Hecke order is equation order Z[" << gen <<"] but with non-standard basis.";
          else
            cout << " - Hecke order contains equation order Z[" << gen <<"] with index " << ind <<".";
        }
      cout << endl;
    }
  if (triv_char && AL)
    {
      cout << endl;
      display_AL();
    }
  if (aP)
    {
      cout << endl;
      display_aP(aP);
    }
  if (principal_eigs)
    {
      cout << endl;
      display_principal_eigs();
    }
  if (triv_char && traces)
    {
      cout << endl;
      cout << "First " << trace_list.size() << " traces: " << trace_list << endl;
    }
}

// Display aP data (trivial char or C4 fields)
//#define CHECK_TRACES
void Newform::display_aP(int aPformat) const
{
  if (aPmap.empty())
    {
      cout << "No aP known" << endl;
      return;
    }
  if (aPformat==0) // no format specified!
    return;

  int aPrel = aPformat&1, aPabs = aPformat&2, aPcoords = aPformat&4;
  ZZ ind = (d==1? ZZ(1) : HO.get_order_index());
  int is_eqn_order = HO.is_equation_order(); // not just index=1: basis must be standard

  if (abs_deg>1 && aPcoords)
    {
      if (!is_eqn_order)
        {
          FieldElement gen = HFabs->gen(), gen_power = (*HFabs)(1);
          cout << "Coordinates of power basis in Hecke order:\n";
          for (int i=0; i<abs_deg; i++)
            {
              cout << gen_power << "\t = "
                   << HO.integral_coords(gen_power) << endl;
              if (i < abs_deg-1) gen_power *= gen;
            }
          cout << endl;
          // cout << "H0.get_pcm()^t = \n" << transpose(HO.get_pcm()) << endl;
        }
    }

  cout << "aP for first " << aPmap.size() << " primes:" << endl;
  for (auto x : aPmap)
    {
      const Quadprime P = x.first;
      const FieldMQElement aP = x.second;
      cout << P << ":\t";

      int nf = 0; // counts how many forms have been shown
      // Show eigs in relative format if aPrel
      if (aPrel)
        {
          cout << aP;
          nf ++;
        }

      // Show eigs in absolute format if aPabs and relevant
      if (Quad::class_group_2_rank && HFrel->rank()>0 && aPabs)
        {
          if (nf)
            cout << " \t= ";
          cout << aPmap_abs.at(P);
          nf++;
        }

      // Show eigs as integer vectors if aPcoords
      if (aPcoords && ( (abs_deg>1) || (nf==0) ) )
        {
          if (nf)
            cout << " \t= ";
          vec_m v = aPmap_int_coords.at(P);
          if (abs_deg==1)
            cout << v[1];
          else
            cout << v;
        }

      int Pbad = std::find(nsp->badprimes.begin(), nsp->badprimes.end(), P) != nsp->badprimes.end();
      if (Pbad) // P divides the level
        {
          auto it = eQmap.find(P); // do we have the AL eigenvalue?
          if (it != eQmap.end()) // yes
            {
              cout << "\t(AL eigenvalue = " << it->second << ")";
            }
          else // no AL eigenvalue
            {
              cout << "\t(no AL eigenvalue";
              if (!triv_char)
                cout << ", aP not determined";
              cout << ")";
            }
        }

      cout << endl;
    }
}

// Display A-L eigenvalues (trivial char or C4 fields)
void Newform::display_AL() const
{
  if (N.norm()==1)
    {
      cout << "No Atkin-Lehner eigenvalues as level is (1)" << endl;
      return;
    }
  cout << "Atkin-Lehner eigenvalues:" << endl;
  for (auto x: eQmap)
    cout << x.first << ":\t" << x.second << endl;
}

// Display principal eigenvalues
void Newform::display_principal_eigs() const
{
  cout << "Eigenvalues of principal operators:" << endl;
  for (auto x: eigmap)
    cout << x.first.second << ":\t" << x.second << endl;
}

// return +1 for base-change, -1 for twisted bc, 0 for neither, 2 for don't know
int Newform::base_change_code(void) const
{
  if (bc==1) return 1;
  else if (bct==1) return -1;
  else if (bct==0) return 0;
  else return 2;
}

map<Quadprime, FieldMQElement> Newform::TP_eigs(int ntp, int verbose)
{
  if (aPmap.empty())
    compute_eigs(ntp, verbose);
  return aPmap;
}

map<Quadprime, int> Newform::AL_eigs(int ntp, int verbose)
{
  if (eQmap.empty())
    compute_AL_eigs(ntp, verbose);
  return eQmap;
}

map<pair<int,string>, FieldMQElement> Newform::principal_eigs(int nap, int verbose)
{
  if (eigmap.empty())
    compute_principal_eigs(nap, verbose);
  return eigmap;
}



// List of T(P) values with P in standard order
vector<FieldElement> Newform::aPlist() const
{
  vector<FieldElement> aP(aPmap_abs.size());
  std::transform( aPmap_abs.begin(), aPmap_abs.end(), aP.begin(),
                  [](const auto&  x){return x.second;} );
  return aP;
}

// List of W(Q) values with Q in standard order
vector<int> Newform::eQlist() const
{
  vector<int> aQ(eQmap.size());
  std::transform( eQmap.begin(), eQmap.end(), aQ.begin(),
                  [](const auto&  x){return x.second;} );
  return aQ;
}

// filename
string Newform::filename() const
{
  stringstream s;
  s << newspaces_directory() << "/" << short_label();
  return s.str();
}

string Newspace::filename()
{
  stringstream s;
  s << newspaces_directory() << "/" << short_label();
  return s.str();
}

// Use to reset the variable names to match the label 'lab'
void Newform::set_vars()
  {
    F0->set_var(lab+string("0"));
    F->set_var(lab);
    if (HFrel->rank())
      HFabs->set_var(lab+string("1"));
  }

// Use after sorting to reset the numbers and variable names
void Newform::set_index(int i)
  {
    index = i;
    lab = codeletter(i-1);
    set_vars();
  }

// newform file output only implemented for forms with trivial
// character or over C4 fields
void Newform::output_to_file() const
{
  if (!(is_C4() || triv_char))
    return;
  ofstream out;
  out.open(filename().c_str());

  // Field, level, letter-code:
  out << field_label() << " "
      << nsp->short_label() << " "
      << lab << endl;

  int n2r = Quad::class_group_2_rank;

  // Principal dimension
  out << dimension(0);
  // only if class number even..
  if (n2r)
    {
      // full dimension:
      out << " " << dimension(1);
      // character
      out << " ";
      vec_out(out, epsvec, "", ""); // no pre-/post []
    }
  out << endl;

  // Principal Hecke field:
  out << F->str(1) << endl;  // raw=1

  // Full Hecke field (even class number only)

  int r = HFrel->rank();
  if (n2r)
    {
      // Multiquadratic extension data:
      out << HFrel->str(1) << endl;  // raw=1

      if (r)
        {
          // Absolute field:
          out << HFabs->str(1) << endl;  // raw=1

          // Embedding of F into HFabs: matrix entries and denom
          out << abs_emb.str(1) << endl;

          // Images of sqrt gens in HFabs:
          for (auto g: im_gens)
            {
              out << g.str(1) << " ";
            }
          out << endl;
        }

      // Unramified self-twist discriminant or 0:
      out << CMD << endl ;

      // Number of nontrivial unramified quadratic twists up to Galois conjugace:
      out << unramified_twist_discriminants.size() << " ";
      vec_out(out, unramified_twist_discriminants, "", ""); // no pre-/post []
      out<< endl;
    }
  out<< endl;

  // Output Hecke order (integral basis data for absolute Hecke field)
  out << HO.get_order_index() << " ";
  vec_out(out, HO.get_pcm().get_entries(), " ", " ", " ");
  out << endl<<endl;

  // Base-change code  +1 for base-change, -1 for twisted bc, 0 for neither, 2 for don't know
  out << base_change_code() << endl<<endl;

  if (triv_char)
    {
      // Output A-L eigenvalues if computed, else output nothing
      vector<Quadprime> bads = nsp->badprimes;
      for (auto& Q: bads)
        {
          int eQ = (eQmap.empty()? 0 : eQmap.at(Q));
          out << prime_label(Q) << " " << eQ << endl;
        }
      out << endl;
    }

  // Output aP, preserving the order of the primes in the list
  for (const auto& x: aPmap)
    {
      out << x.first << " " << flush << x.second.str(1) << endl;
    }
} // end of Newform::output_to_file()

//#define DEBUG_TWIST

// Construct another newform which is the unramified quadratic twist
// of this one by D, where D is a discriminant divisor
Newform Newform::unram_quadratic_twist(const INT& D) const
{
#ifdef DEBUG_TWIST
  cout << "About to twist one newform by " << D << endl;
#endif
  Newform f = *this; // copy

  // Twist aP (change a copy then reassign):
  auto aPmapD(aPmap);
  for (const auto& x: aPmap)
    {
      auto P = x.first;
      if (P.genus_character(D) == -1)
        aPmapD[P].negate();
    }
  f.aPmap = aPmapD;

  // Twist eQ (change a copy then reassign):
  auto eQmapD(eQmap);
  for (const auto& x: eQmap)
    {
      auto Q = x.first;
      if (Q.genus_character(D) == -1)
        eQmapD[Q] *= -1;
    }
  f.eQmap = eQmapD;

  // Twist aM and traces:
  Qidealooper Mloop(1, I2long(maxP), 1, 1); // 1: both conjugates; 1: sorted
  int iM=0;
  while (Mloop.not_finished())
    {
      Qideal M = Mloop.next();
#ifdef DEBUG_TWIST
      cout << "Ideal M = " << M << " has character " << M.genus_character(D) <<endl;
#endif
      if (M.genus_character(D) == -1)
        {
#ifdef DEBUG_TWIST
          cout << "Before twisting, aM = " << f.aMmap[M] << " with trace " << f.trace_list[iM] << endl;
#endif
          f.aMmap[M].negate();
          f.trace_list[iM] *= -1;
#ifdef DEBUG_TWIST
          cout << "After twisting, aM = " << f.aMmap[M] << " with trace " << f.trace_list[iM] << endl;
#endif
        }
      iM++;
    }
  return f;
}

//#define DEBUG_UNRAM_TWISTS

void Newform::set_unramified_twist_discriminants()
{
  if (Quad::class_group_2_rank==0)
    return;
  if (!triv_char)
    return;
  unramified_twist_discriminants.clear();

#ifdef DEBUG_UNRAM_TWISTS
  cout << "Determining all unramified quadratic twists up to Galois conjugacy" <<endl;
  cout << "  genus_classes_no_ext =    " << genus_classes_no_ext << endl;
  cout << "  genus_class_no_ext_ideals " << genus_class_no_ext_ideals << endl;
#endif
  // We use the subgroup H of the genus class group whose element list
  // is genus_classes_no_ext with representative ideals in
  // genus_class_no_ext_ideals.

  // Special case 1: genus_classes_no_ext = [0]. Then all unramified
  // quadratic twists are conjugates, so we return an empty list.
  // This will always be the case if the class number is odd, so the
  // class group's 2-rank is 1.

  int nclasses = genus_classes_no_ext.size();
  if (nclasses == 1)
    {
#ifdef DEBUG_UNRAM_TWISTS
      cout << "No nontrivial unramified quadratic twists up to Galois conjugacy" << endl;
#endif
    return;
    }

  // Special case 2: genus_classes_no_ext = all genus classes. Then
  // all unramified quadratic twists are pairwise non-conjugate, so we
  // return all of them (except the trivial one).  This is the only
  // other case if the class group's 2-rank is 1.

  int n2 = Quad::class_group_2_torsion.size();

  if (nclasses == n2)
    {
#ifdef DEBUG_UNRAM_TWISTS
      cout << "All nontrivial unramified quadratic twists are distinct up to Galois conjugacy" << endl;
      cout << " - all discriminant factors: " << Quad::all_disc_factors << endl;
#endif
      unramified_twist_discriminants.resize(Quad::all_disc_factors.size()-1);
      std::copy(Quad::all_disc_factors.begin()+1, Quad::all_disc_factors.end(),
                unramified_twist_discriminants.begin());
#ifdef DEBUG_UNRAM_TWISTS
      cout << "The nontrivial unramified quadratic twists up to Galois conjugacy are "
           << " by D in " << unramified_twist_discriminants << endl;
#endif
      return;
    }

  // Now the class group's 2-rank must be at least 2.

#ifdef DEBUG_UNRAM_TWISTS
  cout << "Finding D such that the unramified quadratic twists by D are nontrivial and distinct up to Galois conjugacy" << endl;
#endif
  // genus_class_no_ext_ideals is a list of ideals in the classes in
  // genus_classes_no_ext.size().  To find a list of the twists D we
  // need, we evaluate the genus character for D at all of these and
  // only keep D if the list of values is new.
  vector<vector<int>> D_values_list(1, vector<int>(genus_class_no_ext_ideals.size(), 1));
  for (auto& D : Quad::all_disc_factors)
    {
      if (!D.is_one())
        {
          vector<int> D_values(genus_class_no_ext_ideals.size());
          std::transform(genus_class_no_ext_ideals.begin(), genus_class_no_ext_ideals.end(),
                      D_values.begin(),
                      [D](Qideal& I){return I.genus_character(D);});
          auto it = std::find(D_values_list.begin(), D_values_list.end(), D_values);
          if (it == D_values_list.end())
            {
              D_values_list.push_back(D_values);
              unramified_twist_discriminants.push_back(D);
            }
        }
    }
#ifdef DEBUG_UNRAM_TWISTS
  cout << "The nontrivial unramified quadratic twists up to Galois conjugacy are "
       << " by D in " << unramified_twist_discriminants << endl;
#endif
}

// Construct all newforms which are nontrivial unramified quadratic
// twists of this one, up to Galois conjugacy
vector<Newform> Newform::all_unram_quadratic_twists() const
{
  vector<Newform> twisted_newforms; // will hold the result
  if ((Quad::class_group_2_rank==0) ||  (!triv_char))
    return twisted_newforms;

  twisted_newforms.reserve(unramified_twist_discriminants.size());
  for (const auto& D : unramified_twist_discriminants)
    {
#ifdef DEBUG_UNRAM_TWISTS
      cout << "Applying unramified quadratic twist  by " <<  D << endl;
#endif
      Newform fD = unram_quadratic_twist(D);
      twisted_newforms.push_back(fD);
    }
  return twisted_newforms;
}

// Input newform data (needs lab to be set to construct the filename).
// Returns 0 if data file missing, else 1
int Newform::input_from_file(int verb)
{
  // verb=2; // for debugging
  string fname = filename();
  if (verb)
    cout << "Reading newform " << lab << " from " << fname << " (verb="<<verb<<")"<<endl;

  ifstream fdata(fname.c_str());
  if (!fdata.is_open())
    {
      cerr << "Newform file " << fname << " missing" << endl;
      return 0;
    }
  // Check field, level, letter-code:
  string dat;
  fdata >> dat;
  assert (dat==field_label());
  fdata >> dat;
  assert (dat==nsp->short_label());
  fdata >> dat;
  assert (dat==lab);

  int n2r = Quad::class_group_2_rank;

  // Principal dimension and (if class number even) full dimension:
  fdata >> d;
  abs_deg = d;
  if (n2r)
    fdata >> abs_deg;
  if (verb>1)
    cout << "--> Principal dim = " << d << " full dim = " << abs_deg << endl;
  // character vector epsvec
  triv_char = 1;
  epsvec.resize(n2r);
  if (n2r)
    {
      for (auto&e: epsvec)
        fdata >> e;
      // set triv_char flag
      triv_char = std::all_of(epsvec.cbegin(), epsvec.cend(), [](int i) { return i == +1; });
      if (verb>1)
        {
          cout << "--> Character = " << epsvec;
          if (triv_char) cout << " (trivial)";
          cout << endl;
        }
    }

  // Principal Hecke field:
  F = new Field();
  F->read(fdata);
  if (verb>1)
    cout << "--> Principal field is " << *F << endl;
  F0 = new Field();
  *F0 = *F; // different pointer, same field data
  Fiso = FieldIso(*F0, *F, mat_m::identity_matrix(d));

  // Full Hecke field data (if class number even)
  HFrel = new FieldMQExt(*F);
  HFabs = new Field();

  if (n2r)
    {
      // Multiquadratic extension data:
      HFrel->read(fdata);
      if (verb>1)
        cout << "--> Field-mod-squares data: " << *HFrel << endl;
      int HFrel_rk = HFrel->rank();

      if (HFrel_rk)
        {

          // Absolute field:
          HFabs->read(fdata);
          if (verb>1)
            cout << "--> Absolute field: " << *HFabs << endl;

          // Embedding of F into HFabs: matrix entries and denom
          abs_emb = FieldIso(*F, *HFabs);
          fdata >> abs_emb; // just reads the matrix
          if (verb>1)
            {
              cout << "--> Embedding into absolute field: " << abs_emb << endl;

              // Images of sqrt gens in HFabs:
              cout << "--> # sqrt generators =  " << HFrel_rk << endl;
            }
          im_gens.resize(HFrel_rk, FieldElement(*HFabs));
          for (auto& g: im_gens)
            fdata >> g;
          if (verb>1)
            cout << "--> sqrt gens in absolute field: " << im_gens << endl;
        }
      else
        {
          HFabs = F;
          abs_emb = FieldIso(*F); // identity
        }

      // Self-twist discriminant or 0 (if class number even):
      int cmd;
      fdata >> cmd;
      self_twist_flag = (cmd<0);
      CMD = INT(cmd);
      cm = (self_twist_flag? cmd : 1); // 1 means not known
      if (verb>1)
        {
          cout << "--> CMD = " << CMD;
          if (self_twist_flag)
            cout << " (self-twist)";
          cout  << endl;
          cout << "--> cm = " << cm << endl;
        }

      // Number of nontrivial unramified quadratic twists up to Galois conjugace:
      int ntw;
      fdata >> ntw;
      unramified_twist_discriminants.resize(ntw);
      fdata >> unramified_twist_discriminants;
      if (verb>1)
        cout << ntw << " unramified twist discriminants: " << unramified_twist_discriminants << endl;
    }
  else
    {
      HFabs = F;
      abs_emb = FieldIso(*F); // identity
      // cout << "--> Absolute field: " << *HFabs << endl;
      // cout << "--> Embedding into absolute field: " << abs_emb << endl;
      CMD = INT(0);
      cm = 1; // not set
    }

  // read integral basis info for HFabs

  ZZ ib;
  fdata >>ib; // the index of the Hecke order
  // cout << "Read order index = " << ib << endl;
  mat_m bcm(abs_deg,abs_deg);
  fdata >> bcm;
  // cout << "Read bcm = \n" << bcm << endl;
  HO = Order(*HFabs,ib,bcm);
  if (verb>1)
    {
      cout << "Hecke order: " << HO << endl;
      cout << "with power coords matrix " << HO.get_pcm() << endl;
      cout << "and basis matrix " << HO.get_bm() << endl;
    }

  // Base-change code  +1 for base-change, -1 for twisted bc, 0 for neither, 2 for don't know
  int bcc;
  fdata >> bcc;
  bc=bct=-1;
  if (bcc==1)       {bc = bct = 1;}
  else if (bcc==-1) {bc = 0; bct = 1;}
  else if (bcc==0)  {bc = bct = 0;}
  if (verb>1)
    {
      cout << "bc = " << bc << ", bct = " << bct << endl;
    }

  sfe = 0; // dummy value in case of nontrivial character
  if (triv_char)
    {
      fdata >> ws;
      sfe = -1;
      //cout << "Now reading eQ for Q in " << nsp->badprimes <<endl;
      // A-L eigenvalues (will read nothing if level is (1))
      for (auto Q: nsp->badprimes)
        {
          string Qlab = prime_label(Q);
          if (verb>1)
            cout << "reading AL eig for Q = " << Qlab << endl;
          fdata >> dat;
          if (verb>1)
            cout << "--> Q has label " << Qlab << ", file label is " << dat << endl;
          if (dat!=Qlab)
            cerr << "!!! Q has label " << Qlab << " but read label is " << dat << endl;
          assert (dat==Qlab);

          int eQ;
          fdata >> eQ;
          eQmap[Q] = eQ;
          sfe *= eQ;
          if (verb>1)
            cout << "AL eigenvalue for " << Qlab << " is " << eQ << endl;
        }
    }

  // aP
  string Plab;
  Quadprime P;
  FieldMQElement aP((*F)(0), *HFrel);
  // read whitespace, so if there are no aP on file it does not try to read any
  fdata >> ws;
  // keep reading lines until end of file
  while (!fdata.eof())
    {
      fdata >> Plab; // prime label
      if (verb>1)
        cout << "read prime label " << Plab << flush;

      P = Quadprime(Plab);
      if (verb>1)
        cout << "--> P = " << P  << flush;

      fdata >> aP;
      aPmap[P] = aP;
      if (verb>1)
        cout << ": a_P = " << aP  << endl;

      fdata >> ws;  // eat whitespace, including newline
    }
  restore_aP_data(); // transform and store aP values in the abs and int dicts
  if (verb)
    {
      cout << "After reading everything from " << fname <<":" << endl;
      display();
    }
  return 1;
}

  // output data for this Newspace (or conjugate) and each Newform
  // NB the newspace file includes full newform dimension data,
  // including multiplicities, for forms with trivial character and
  // also *for C4 fields only at present* for forms with quartic
  // character.
void Newspace::output_to_file(int debug)
{
  ofstream out;
  out.open(filename().c_str());

  // Field, level, number of newforms:
  out << field_label() << " "  <<  short_label()  << " "  << newforms.size() << endl;
  if (newforms.empty())
    {
      out.close();
      return;
    }
  if (debug)
    {
      cout << "\n------------------------------------" <<endl;
      cout << "field, level, #homological newforms: " << field_label() << " "  <<  short_label()  << " "  << newforms.size() << endl;
    }

  // List of homological dimensions:

  vector<int> dims = dimensions(0);
  for (auto d: dims) out << " " << d;
  out << endl;
  if (debug)
    {
      cout << "homological dims: ";
      for (auto d: dims) cout << " " << d;
      cout << endl;
    }
  int n2r = Quad::class_group_2_rank;

  //  For even class number only:
  if (n2r)
    {
      int nchi = 1<<n2r;
      int nchi2 = nchi/2; // only used when nchi is even

      //  List of full dimensions (one per homological newform):
      dims = dimensions(1);
      for (auto d: dims)
        out << " " << d;
      out << endl;
      if (debug)
        {
          cout << "full dims: ";
          for (auto d: dims)
            cout << " " << d;
          cout << endl;
        }

      // List of  trivial character flags:
      for (const auto& f: newforms)
        out << " " << f.triv_char;
      out << endl;
      if (debug)
        {
          cout << "Trivial char? ";
          for (const auto& f: newforms)
            cout << " " << f.triv_char;
          cout << endl;
        }

      // List of  self-twist discriminants or 0:
      for (const auto& f: newforms)
        out << " " << f.CMD;
      out << endl;
      if (debug)
        {
          cout << "Self twist? ";
          for (const auto& f: newforms)
            cout << " " << f.CMD;
          cout << endl;
      // List of  newform dimensions with multiplicities:
          cout << "Newforms dimensions with multiplicities:\n";
        }
      for (const auto& f: newforms)
        {
          int d = f.dimension(1);
          int ntw = (f.CMD==0? nchi: nchi2);
          if (!f.triv_char) ntw*=2;
          int n = ntw >> f.HFrel->rank();
          if (debug)
            {
              cout << "Full Hecke field degree: " << d << endl;
              cout << "# twists: " << ntw <<endl;
              cout << "Multiplicity: " << n <<endl;
              cout << "Newform dims with multiplicity: ";
            }
          // output either nchi or nchi2 copies of d
          for (int i=0; i<n ; i++)
            {
              out << " " << d;
              if (debug) cout << " " << d;
            }
          if (debug)
            cout <<endl;
        }
      out << endl;
      if (debug)
        cout <<endl;
    }

  out.close();
  if (debug)
    cout << "------------------------------------\n" <<endl;
  for (const auto& f: newforms)
    {
      if (is_C4() || f.triv_char)
        f.output_to_file();
    }
} // end of Newspace::output_to_file

int Newspace::input_from_file(const Qideal& level, int verb)
{
  verbose = verb;
  N = level;
  level_label = label(N);
  if (verb)
    cout << "In Newspace::input_from_file() with N="<<level_label << " = " << N << endl;
  Ndivs = alldivs(N, 1); // 1 for proper, i.e. excude N itself
  badprimes = N.factorization().sorted_primes();

  string fname = filename();
  ifstream fdata(fname.c_str());
  if (!fdata.is_open())
    {
      cerr << "File " << fname << " not available for Newspace input" << endl;
      return 0;
    }
  string dat;
  fdata >> dat;
  assert (dat==field_label());
  fdata >> dat;
  assert (dat==level_label);
  int nnf;
  fdata >> nnf;
  if (verb)
    cout << "-> Level "<<level_label<<" has " << nnf << " newforms in "<<fname<<endl;
  if (nnf==0)
    {
      fdata.close();
      return 1;
    }

  vector<int> pdims(nnf);
  fdata >> pdims;
  if (verb>1)
    cout << "-> dims: " << pdims <<endl;
  vector<int> fdims = pdims;
  vector<int> triv_char_flags(nnf, 1); // all are 1 if class number odd
  int n2r = Quad::class_group_2_rank;
  if (n2r)
    {
      // read full hecke degrees
      fdata >> fdims;
      if (verb>1)
        cout << "-> full dims: " << fdims <<endl;

      // read trivial character flags
      fdata >> triv_char_flags;
      if (verb>1)
        cout << "-> trivial character flags: " << triv_char_flags <<endl;
    }

  int C4 = is_C4();
  for (int i=1; i<=nnf; i++)
    {
      if (C4 || triv_char_flags[i-1])
        {
          if (verb)
            cout << "About to read newform #" << i << " from file" << endl;
          newforms.push_back(Newform(this, i, verb));
        }
    }

  if (verb>1)
    {
      cout << "Finished reading Newspace data with " << nnf << " newforms from " << fname << endl;
      for (int i=0; i<nnf; i++)
        {
          int tc = triv_char_flags[i];
          if (C4 || tc)
            {
              cout << "#" << (i+1) << ": " << "dim = " << pdims[i];
              if (n2r)
                cout << ", full dim = " << fdims[i];
              if (C4)
                cout << (tc? ", trivial" : ", non-trivial") << " character";
              cout << endl;
            }
        }
    }
  fdata.close();
  return 1;
}

//#define DEBUG_TWIST

// For each newform f, create and append all its unramified
// quadratic twists and resort.  This does nothing if the class
// number is odd.  We only add twists which are not Galois
// conjugates: that is, we twist by D in nontrivial cosets of a
// subgroup of the group of all discriminant divisors.
void Newspace::add_unram_quadratic_twists()
{
  if (Quad::class_group_2_rank == 0)
    return;

#ifdef DEBUG_TWIST
  cout << "Applying unramified quadratic twists " << endl;
#endif
  vector<Newform> all_extra_newforms;
  for ( const auto& nf : newforms)
    if (nf.triv_char)
      {
        vector<Newform> extra_newforms = nf.all_unram_quadratic_twists();
#ifdef DEBUG_TWIST
        cout << "Adding " << extra_newforms.size() << " extra newforms, ";
#endif
        all_extra_newforms.insert(all_extra_newforms.end(), extra_newforms.begin(), extra_newforms.end());
#ifdef DEBUG_TWIST
        cout << "number is now " << newforms.size() << endl;
#endif
      }
  newforms.insert(newforms.end(), all_extra_newforms.begin(), all_extra_newforms.end());
#ifdef DEBUG_TWIST
  cout << "Resorting newforms with all the twists included..." << flush;
#endif
  sort_newforms();
#ifdef DEBUG_TWIST
  cout << "done." << flush;
#endif
}

// output basis for the Hecke field and character of all newforms

// NB This is not const, since unramified quadratic twists share
// Hecke field pointers but we want to output them with different
// field variable names to match their labels.
void Newspace::display_newforms(int aPformat, int AL, int principal_eigs, int traces, int triv_char_only)
{
  for ( auto& nf : newforms)
    {
      if ((!triv_char_only) || nf.triv_char)
        {
          nf.set_vars();
          nf.display(aPformat, AL, principal_eigs, traces);
          cout<<endl;
        }
    }
}

// compact output of all newforms
void Newspace::list_newforms(int triv_char_only)
{
  for ( auto& nf : newforms)
    {
      if ((!triv_char_only) || nf.triv_char)
        {
          nf.set_vars();
          cout << nf.one_line() << endl;
        }
    }
}

// Return a list of the degrees of the principal or full Hecke fields
vector<int> Newspace::dimensions(int full) const
{
  vector<int> dims(newforms.size());
  std::transform(newforms.begin(), newforms.end(), dims.begin(),
                 [full](const Newform& nf){return nf.dimension(full);});
  return dims;
}

mat_m Newspace::heckeop(const gmatop& T, int cuspidal, int dual) const
{
  return to_mat_m(H1->calcop(T, cuspidal, dual, 0)); // 0 display
}

mat_m Newspace::heckeop(const matop& T, int cuspidal, int dual) const
{
  return to_mat_m(H1->calcop(T, cuspidal, dual, 0)); // 0 display
}

mat_m Newspace::heckeop(Quadprime& P, int cuspidal, int dual)
{
  return heckeop(AutoHeckeOp(P, N), cuspidal, dual);
}

// Conjugate Newspace data: NB this *only* conjugates data needed for
// output_to_file(), not everything!  Call this on a copy of the Newspace.
void Newspace::conjugate(int debug)
{
  if (debug)
    cout << "Conjugating newspace data for level = " << N << " with bad primes " << badprimes << endl;

  // Conjugate the level:
  Qideal Nbar = N.conj();
  if (N==Nbar) //   nothing more to do
    return;

  N = Nbar;
  level_label = label(N);

  // Conjugate the bad primes list and sort:
  vector<Quadprime> badprimes_conj(badprimes.size());
  std::transform(badprimes.begin(), badprimes.end(), badprimes_conj.begin(), [](const Quadprime& Q){return Q.conj();});
  std::sort(badprimes_conj.begin(), badprimes_conj.end());
  badprimes = badprimes_conj;

  if (debug)
    {
      cout << "Conjugate level = " << N << " with bad primes " << badprimes << endl;
      cout << "Now conjugating individual newforms"<<endl;
    }

  // Conjugate aq and ap (and traces for sorting if trivial character) for each newform:

  for (auto f = newforms.begin(); f!=newforms.end(); f++)
    {
      f->nsp=this;
      f->conjugate(debug);
    }

  // Resort the list of conjugated newforms

  if (debug)
    cout<<"Finished conjugating individual newforms, now resorting"<<endl;
  sort_newforms();
  if (debug)
    cout<<"Finished sorting newforms"<<endl;
}

// Conjugate Newform data: NB this *only* conjugates data needed for
// output_to_file(), not everything!  Before calling this the ambient
// Newspace's conjugate() method should have conjugates the level and
// list of bad primes
void Newform::conjugate(int debug)
{
  N = nsp->N;

  if (debug)
    {
      cout << "Conjugating data for Newform " << index << " at conjugate) level " << N << endl;
      cout << "Before conjugation, bad primes: " << nsp->badprimes << endl;
      cout << "AL eigenvaluesL\n";
      for (auto QeQ: eQmap)
          cout<<QeQ.first<<": "<<QeQ.second<<endl;
    }

  map<Quadprime, int> eQmap_conj;
  for (const auto& Q:  nsp->badprimes)
    eQmap_conj[Q] = eQmap[Q.conj()];
  eQmap = eQmap_conj;

  if (debug)
    {
      cout << "After conjugation, bad primes: " << nsp->badprimes << endl;
      cout << "AL eigenvaluesL\n";
      for (auto QeQ: eQmap)
        cout<<QeQ.first<<": "<<QeQ.second<<endl;
      cout << "Conjugate eQ values:  " << eQlist() << endl;
    }

  // Conjugate the aP maps (for all P, not just good P, both as
  // FieldElement-s in aPmap_abs and as integral coefficients in
  // aPmap_int_coords, by swapping the values at P, P.conj().  Also,
  // if the character is nontrivial (then we must have C4 class group,
  // or there would not be any a(P) anyway), we also swap the factors
  // (1+i) and (1-i), as otherwise we would be storing a newform with
  // character chi_3 not chi_1.  The conj() method for class
  // FieldMQElement does this.

  map<Quadprime, FieldMQElement> aPmap_conj;
  map<Quadprime, FieldElement> aPmap_abs_conj;
  map<Quadprime, vec_m> aPmap_int_coords_conj;
  for ( auto PaP: aPmap) // just to get all the primes, in order
    {
      const auto& P = PaP.first;
      const auto& P_conj = P.conj();
      const auto& it = aPmap.find(P_conj);
      assert (it!=aPmap.end());

      FieldMQElement aPconj = it->second; // = a(Pconj) in relative field
      if (!triv_char)
        aPconj = aPconj.conj(); // see preceding comment
      aPmap_conj[P] = aPconj;

      FieldElement aPconj_abs = embed_eigenvalue(aPconj, abs_emb, im_gens);
      aPmap_abs_conj[P] = aPconj_abs;

      // Skip to next P in degree 1 as  we do not use aPmap_int_coords
      if (abs_deg==1)
        continue;

      aPmap_int_coords_conj[P] = HO.integral_coords(aPconj_abs);
    }

  aPmap = aPmap_conj;
  aPmap_abs = aPmap_abs_conj;
  aPmap_int_coords = aPmap_int_coords_conj;

  if (debug)
    {
      cout << "Conjugate aP values:  " << endl;
      for (auto PaP: aPmap) cout<<PaP.first<<": "<<PaP.second<<endl;
    }

  // For newforms with trivial character, recompute the coefficients
  // aM and traces, so that sorting works
  if (triv_char || is_C4())
    {
      aMmap.clear();
      trace_list.clear();
      compute_coefficients();
    }
}

// function to compare compatibility between a newform and a (dimension 1) Newform

int compare_dim1_newforms(const newform& f, const Newform& F, int verbose)
{
  string lab = F.long_label();
  int ok = 1;

  // check that the labels agree (implying that the fields and levels are equal as well as the suffix)
  if (lab != f.long_label())
    {
      if (verbose) cout << "F has label " << lab << ", but f has " << f.long_label() << endl;
      ok = 0;
    }
  // check that F has dim 1
  if (F.dimension() != 1)
    {
      if (verbose) cout << lab << ": F has dimension " << F.dimension() << ", not 1 " << endl;
      ok = 0;
    }
  // check W-eigenvalues:
  if (F.eQlist() != f.aqlist)
    {
      if (verbose) cout << lab << ": F has AL-eigenvalues\n" << F.eQlist() << ", but f has\n" << f.aqlist << endl;
      ok = 0;
    }
  // check signs:
  if (F.get_sfe() != f.sfe)
    {
      if (verbose) cout << lab << ": F has sign " << F.get_sfe() << ", but f has " << f.sfe << endl;
      ok = 0;
    }
  // check T-eigenvalues:
  vector<FieldElement> FaP = F.aPlist();
  vector<long> faP = f.aplist;
  if (FaP.size() > faP.size())
    {
      if (verbose>1) cout << lab << ": reducing F's aP list from " << FaP.size() << " to " << faP.size() << " entries" << endl;
      FaP.resize(faP.size());
    }
  else
    if (faP.size() > FaP.size())
      {
        if (verbose>1) cout << lab << ": reducing f's aP list from " << faP.size() << " to " << FaP.size() << " entries" << endl;
        faP.resize(FaP.size());
      }
  vector<long> Fap(FaP.size());
  std::transform(FaP.begin(), FaP.end(), Fap.begin(), [](auto& x){return I2long(num(x.get_val()));});
  if (faP!=Fap)
    {
      if (verbose) cout << lab << ": F has aP\n" << Fap << ", but f has\n" << faP << endl;
      ok = 0;
    }

  // Compare base-change status (yes, yes up to twist, no, unknown)
  // Convert more detailed value for dim-1 newforms
  int f_bcc = f.bc;
  int f_bc = (f_bcc==4? 2 : sign(f_bcc));
  int F_bc = F.base_change_code();
  // cout << lab << ": f_bcc = " << f_bcc << ", f_bc = " << f_bc << ", F_bc = " << F_bc << endl;
  if (f_bc!=F_bc)
    {
      if (verbose) cout << lab << ": F has base change code " << F_bc << ", but f has " << f_bc << endl;
      ok = 0;
    }

  // compare cm codes (-d or 0 or 1 if not set)
  if ((f.cm!=F.cm_code()) && F.cm_code()!=1 /* not set */)
    {
      if (verbose) cout << lab << ": F has CM code " << F.cm_code() << ", but f has code " << f.cm << endl;
      ok = 0;
    }

  // compare self-twist discriminants (D or 0, always set)
  if (f.CMD!=F.self_twist_discriminant())
    {
      if (verbose) cout << lab << ": F has CMD = " << F.self_twist_discriminant() << ", but f has " << f.CMD << endl;
      ok = 0;
    }
  return ok;
}
