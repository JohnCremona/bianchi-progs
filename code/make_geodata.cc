// FILE MAKE_GEODATA.CC: creates a geodata file for a field if does
// not already exist, using Swan's algorithm + tessellation code

#include "geometry.h"
#include "swan.h"

#define VERBOSE 0 // verbose setting to use if not overridden locally

int main ()
{
  int verbose = VERBOSE;
  long D;
  cerr <<"Verbose? "; cin>>verbose; cerr<<endl;
  cerr << "Enter field (square-free d or absolute discriminant D): " << flush;  cin >> D;
  cerr << endl;

  long d = (D%4==0? D/4: D);
  long maxpnorm=100;
  Quad::field(d,maxpnorm);

  if (verbose)
    Quad::displayfield(cout);
  else
    cout << "Field Q(sqrt("<<-d<<"))\tdiscriminant = -"<<D<<endl;

  // See if precomputed geometry data already exists

  string geodata_dir = getenv_with_default("GEODATA_DIR", "geodata");
  if (verbose)
    cout << "Reading data from " << geodata_dir << "/geodata_"<<d<<".dat if possible, else creating from scratch..." <<endl;
  Quad::setup_geometry(geodata_dir, verbose);
  if (verbose)
    cout << "done."<<endl;
  cout << "Summary of tessellation:\n";
  cout << "Vertices:\n";
  cout <<  "\t" << Quad::SD.get_alphas().size()<<" principal, "<<Quad::SD.get_sigmas().size()-1<<" non-principal"<<endl;
  cout << "Faces:\n";
  int nT = Quad::SD.T_faces.size() + 1;  // +1 for the 'universal' {0,1,oo} triangle
  if ((d==19)||(d==43)||(d==67)||(d==163)) nT +=2; // 'standard' triangles  {oo,w/2,(w-1)/2} or {oo,w/2,(w+1)/2}
  cout << "\t" << nT << " principal triangles" << endl;
  cout << "\t" << Quad::SD.U_faces.size() << " singular triangles" << endl;
  cout << "\t" << Quad::SD.Q_faces.size() << " squares" << endl;
  cout << "\t" << Quad::SD.H_faces.size() << " hexagons" << endl;
}
