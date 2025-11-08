#include <iostream>
#include <fstream>
#include <Eigen/Dense>
#include <string>
#include <vector>
using Eigen::MatrixXcd ;
using Eigen::VectorXcd ;
using Eigen::MatrixXd ;
using std::vector;

// g++ -std=c++17 -Wall -g -O0 -I"/c/C++/Eigen-5.0.0" -o exo1 exo1.cpp

 
/* Forcer pour avoir l' UTF-8
  C-x RET f utf-8 RETT
C-x C-s
*/


/*
En implémentant (1), écrire une fonction
(val,vec) = maxeig(A, tolerance=1e-8, maxiter=1000, verbose=False)
qui retourne le couple valeur propre / vecteur propre qu’on a considéré. La tolérance
correpond à l’erreur qu’on se permet sur la quantité */


std::pair<std::complex<double>,VectorXcd>  maxeig(MatrixXcd A,const double  tolerance=std::pow(10,-8), const int maxiter=10,const bool verbose=false)

{

  int n,i;
  n=A.rows();
  std::pair<std::complex<double>,VectorXcd> res;
  VectorXcd x_k;
  std::string mes1,mes2;
  double b=1.0/n;
  std::complex<double> R,mu_k,a(b,0);


  mes1=" il n ' y a pas de convergence pour maxi_iter = " +std::to_string(maxiter);
  mes2="la tolerance vaut ";

  
  //std::cout << "a=" << a<< std::endl;

  x_k=VectorXcd::Constant(n,a); // initialization
  // std::cout << "x0=" << x_k<< std::endl;


  for (i=1;i<maxiter;i++)
    {

      // std::cout << "iteration i = " << i <<std::endl;
       mu_k=x_k.dot(A*x_k);

       // mu_k=a;
       //std::cout << "mu_k=" << mu_k<< std::endl;
     
      R=(A*x_k-mu_k*x_k).norm();
       
      //std::cout << "R= " <<R <<std::endl;

	if (std::abs(R)<tolerance)
	  {

	    mes1=" il ya convergence des l'iteration " +std::to_string(i-1);

	    break;
	  }
	x_k=(A*x_k)/((A*x_k).norm()); // mise à jour (updating)
    }
  mes2=mes2+std::to_string((std::abs(R)));
  if (verbose==true)
    {
      std::cout << mes1 <<std::endl;
      std::cout << mes2 <<std::endl;

    }
  res.first=mu_k;
    res.second=x_k;

  return res;
}



//Écrire une fonction de test test_maxeig() qui teste cette fonction :


bool test_maxeig()

{

 std::pair<std::complex<double>,VectorXcd>  res;
 MatrixXd A {{1,2,3},{2,1,4},{2,3,6}};
 MatrixXcd B;

  B=A.cast<std::complex<double>>();

  std::cout << "B " << B  <<std::endl;

  res= maxeig( B,std::pow(10,-8), 100,true);

  return 1;

}

/*
(c) Si (λ, u) est un mode propre de A (i.e. Au = λu), alors pour tout z ∈ C, (λ, zu) aussi, donc
l’erreur sur les vecteurs propres n’est pas ||xk − v1||, il faudrait quotienter par le préfacteur.
On étudiera donc l’erreur sur les vecteurs propres ek := |μk − λ1|. Pour obtenir λ1, on
appellera les librairie,
— np.linalg.eig en python,
— en C++, on peut utiliser
EigenSolver<Matrix3d> es(A);
VectorXcd eigenvalues = es.eigenvalues();
MatrixXcd eigenvectors = es.eigenvectors();
*/


vector<double> error_exp_behavior()

{
  int k,max_k=20;
  double e_k;
  std::pair<std::complex<double>,VectorXcd> res ;
  MatrixXd A {{1,2,3},{2,1,4},{2,3,6}};
  std::complex<double> l1,mu_k;
  vector<double> vect1(max_k);
  Eigen::EigenSolver<MatrixXd> es(A);
VectorXcd eigenvalues = es.eigenvalues();
 int p=1;
 l1=eigenvalues(p);
  for (k=1;k<max_k;k++)
    {
      res=maxeig(A,k+1);
      mu_k=res.first;
      // e_k=std::sqrt((std::conj(mu_k-l1))*(mu_k-l1));

      e_k=std::abs(mu_k-l1);

      vect1.push_back(std::log(e_k));
    }

  return vect1;
}
int main()

{

  int n=3;
  MatrixXcd B =MatrixXcd::Random(n,n),A;

    vector<double> res_vec ;

  /*
  A=(B.adjoint())*B ; // with this defintion we have the guarantees that one can diagiloze A
  // std::cout << "n=" << A.rows()<< std::endl;
  std::pair<std::complex<double>,VectorXcd>  res;
  res= maxeig( A,std::pow(10,-8), 10,true);
  */
  test_maxeig();


  res_vec=error_exp_behavior();

  std::cout << " voici la liste des ln(e_k)" <<std::endl;



    for (size_t i = 0; i < res_vec.size(); ++i) {
        std::cout << res_vec[i] << " ";
    }
    std::cout << std::endl;

  return 0;
}

