#include <iostream>
#include <fstream>
#include <Eigen/Dense>
#include <string>
#include <vector>
#include <ctime>
#include <random>

using Eigen::MatrixXcd ;
using Eigen::VectorXd ;
using Eigen::MatrixXd ;
using std::vector;


//Exercice 2 : Algorithme de Gauss

/*

(a) Écrire une fonction (F,u) = step_trigo(M,d,j) qui effectue la jeme étape du pivot de
Gauss : à partir d’un système Mx = d où M a des zéros en dessous de la diagonale à
gauche de la (j + 1)eme colonne, elle renvoie le (F, u) du système Fx = u équivalent,
où F a maintenant des zéros en-dessous de la diagonale sur cette (j + 1)eme, à partir
de la (j + 2)eme ligne. Écrire une fonction test_step_trigo() qui génère des matrices
j-trigonales supérieures de taille n = 100 et des vecteurs de taille n, et qui effectue cette
étape du pivot.
*/


  // Il s'agit de faire la transformation L_k --> L_k -A_{k,j}/A_{j,j} L_k pour j<k<=n;



std::pair<MatrixXd,VectorXd>  step_trigo(MatrixXd M,VectorXd d,int& j)
  {
    
  //L_j=M.row(j);
    int k,n,p;
MatrixXd F;
VectorXd u;
 std::pair<MatrixXd,VectorXd> res;
F=M;
u=d;
n=M.rows();
 p=j;
 

 for (k=j+1;k<=(n-1);k++)
      {
	/*std::cout << "l_j" << M.row(j) << std::endl;
	  std::cout << "lkj" << M.row(k) << std::endl; */
      F.row(k)=M.row(k)-(M(k,j)/M(j,j))*M.row(j);
      u(k)=d(k)-d(j)*M(k,j)/M(j,j);

      }
  



  res.first=F;
  res.second=u;

  return res;

  }



/*
Écrire une fonction test_step_trigo() qui génère des matrices
j-trigonales supérieures de taille n = 100 et des vecteurs de taille n, et qui effectue cette
étape du pivot.
(b) Écrire une fonction triangularization
*/

  bool  test_step_trigo(const bool verbose=false)

  {


    std::srand(static_cast<unsigned int>(std::time(nullptr))); // Seed RNG
    int n=10,j=4,i,k;
    std::pair<MatrixXd,VectorXd>  res ;
    MatrixXd M=MatrixXd::Random(n,n);
    MatrixXd d=VectorXd::Random(n);

    // pour avoir des matrices j-diagonales
    /*
	std::cout << "M  "  <<std::endl;
	std::cout  << M <<std::endl; */
	// generation d'une matrice j-diaggoale
    for (i=0;i<n;i++)
      {
	for (k=0;k<n;k++)
	  {

	    if ((i>k) and (k<j) )
	  {
	    M(i,k)=0;

	  }
      }

      }
    if( verbose==true)
      {
    std::cout << "La matrice M j-diagonale  "  <<std::endl;
     std::cout  << M <<std::endl;

      std::cout << "Le vecteur  d  "  <<std::endl;
     std::cout  << d <<std::endl;

     res=step_trigo( M, d, j);


    std::cout << "La matrice F  "  <<std::endl;
    std::cout << res.first <<std::endl;

      std::cout << "Le vecteur  u  "  <<std::endl;
     std::cout  << res.second <<std::endl;
      }
  return 1;
  }


/*
Écrire une fonction triangularization(A,b,verbose=False) qui, étant donnée une
matrice A de taille n × n et un vecteur b de taille n, renvoie la matrice triangulaire
supérieure construite à partir du pivot de Gauss, et le vecteur c associé, correspondant
au membre de droite du système quand le pivot est terminé.
*/

std::pair<MatrixXd,VectorXd> triangularization(MatrixXd A,VectorXd b,const bool verbose=false)

{

  std::pair<MatrixXd,VectorXd> res ;
  MatrixXd F;
  VectorXd c;
  int j,n;

  n=A.rows();

  F=A;
  c=b;


   
  for (j=0;j<(n-1);j++)
    {
  res=step_trigo( F, c, j);
  F=res.first;
  c=res.second;
  
   if( verbose==true)
    {
    

      std::cout << "On est à l 'iteration j  " << j <<std::endl;

    std::cout << "La matrice F  "  <<std::endl;
    std::cout << res.first <<std::endl;
    std::cout << "Le vecteur  u  "  <<std::endl;
    std::cout  << res.second <<std::endl;
    }
  
    }

  /*
   if( verbose==true)
    {


      std::cout << "La matrice A  "  <<std::endl;
     std::cout  << A <<std::endl;
     std::cout << "Le vecteur  d  "  <<std::endl;
     std::cout  << b <<std::endl;


    std::cout << "La matrice F  "  <<std::endl;
    std::cout << res.first <<std::endl;
    std::cout << "Le vecteur  u  "  <<std::endl;
    std::cout  << res.second <<std::endl;
    } */
  return res;
}


/*
Implémenter une fonction triangular_system(T,c,verbose=False) qui, étant donnée
une matrice triangulaire supérieure T de taille n×n (dont aucun terme diagonal est nul)
et un vecteur c de taille n, renvoie la solution x du système Tx = c. Faire une fonction
de test pour la tester.

*/

VectorXd triangular_system(MatrixXd T,VectorXd c,const bool verbose=false)

  {

    int n,k,j;
    n=T.rows();
    double s;
    VectorXd x;

    x=VectorXd::Random(n);
    // std::cout << "x " << x <<std::endl;
    int p;

    p=n-1;


    
      	if (verbose==true)

	  {      
	    std::cout << " a l'ierattion i = 1  "  << "  T(n,n) =  " << T(n-1,n-1) <<std::endl;

	     std::cout << " a l'ierattion i = 1  "  << "  c(n-1 =  " << c(p) <<std::endl;
            	     std::cout << " a l'ierattion i = 1  "  << "  T(n,n) =  " << x(p) <<std::endl;

          }

    x(n-1)=c(n-1)/T(n-1,n-1); 
    for (j=n-2;j<=0;j=j-1)



      	if (verbose==true)

	  {      
	    std::cout << " a l'ierattion i " << j << "  T(j,j =  " << T(j,j) <<std::endl;

          }
      {

	s=c(j);

	for (k=j+1;k<n;k++)
	  {
	    s=s-T(j,k)*x(k);
	  }





	x(j)=s/T(j,j);

      }



    return x;
  }

/*
Construire une fonction gauss(A,b,verbose=False) qui donne la solution du problème
Ax = b, en utilisant triangularization et triangular_system. Écrire une fonction de
test qui génère p = 100 matrices et vecteurs de taille q = 20 choisis aléatoirement, et qui
teste la fonction gauss en vérifiant que ||Ax − b|| / ||b|| est petit.
*/

VectorXd   gauss(MatrixXd  A, VectorXd b,const bool verbose=false)
  {

    MatrixXd T ;
    VectorXd x,c;
    std::pair<MatrixXd,VectorXd> res_triang ;
    res_triang=triangularization( A, b,verbose);
    T=res_triang.first;
    c=res_triang.second;
    x=triangular_system( T, c, verbose);

    return x;


  }

bool test_gauss(const bool verbose=false,const double tolerance=std::pow(10,-154))
{
  int p=10,q=4, res,j;
  MatrixXd A_j(q,q);
  VectorXd b_j(q),x_j(q);
  double R_j,t=0;
  int i,k;
  

  for (j=0;j<p;j++)

    {

      //std::srand(static_cast<unsigned int>(std::time(nullptr))); // Seed RNG
      //	Eigen::internal::setRandomSeed(static_cast<unsigned int>(std::time(nullptr)) + j);
      // générateur de qualité
	std::mt19937 gen(std::random_device{}());                
       // valeurs uniformes entre -1 et 1

	std::uniform_real_distribution<double> dist(-1.0, 1.0);
	/*	
      A_j=MatrixXd::Random(q,q);
      b_j=VectorXd::Random(q); */


	// Remplissage
        for(int i = 0; i < q; ++i) {
            b_j(i) = dist(gen);
            for(int k = 0; k < q; ++k)
                A_j(i, k) = dist(gen);
        }

      

	/*std::cout << "A_j" << A_j <<std::endl;
	  std::cout << "b_j" << b_j <<std::endl; */
      x_j= gauss(A_j,b_j,false);
      //std::cout << "x_j" << x_j <<std::endl;
       R_j=(((A_j * x_j) - b_j).norm()) / (b_j.norm());
      //R_j=((A_j*x_j-b_j).norm());
      // std::cout << "R_j" << R_j <<std::endl;
      if(R_j<tolerance)
	{
	  t=t+(1.0/p);
	}

    }
  if (t>0.5)
    {
      std::cout << " en moyenne la methode marche bien " <<std::endl;
       std::cout << " le taux d'acceptance est  " << t <<std::endl;
       res=1;
    }

   else
    {
      std::cout << " en moyenne la methode ne marche pas   " << std::endl;
      std::cout << " le taux d'acceptance est  " << t <<std::endl;
      res=0;
    }

  return res;
}
  int main()


  {

    int n=2;
    MatrixXd M=MatrixXd::Random(n,n),A,b,T;
   
    VectorXd d {{1,1}},c,x;
    int j=0;
    std::pair<MatrixXd,VectorXd>  res ,res1;

     /*

    std::cout << " M = " <<std::endl;
    std::cout << M <<std::endl;


    res=step_trigo( M, d, j);

    std::cout << " F = " <<std::endl;
    std::cout << res.first <<std::endl; */


    //test_step_trigo();

    n=10;
    A=MatrixXd::Random(n,n);
    b=VectorXd::Random(n);

    // x= gauss(A,b,false);


    test_gauss(false);


   
    return 1;

    
  }
