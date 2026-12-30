#ifndef WORKERS_CW_1_H
#define WORKERS_CW_1_H

#include <Rcpp.h>
#include <RcppArmadillo.h>
#include <RcppParallel.h>
using namespace Rcpp;
using namespace RcppParallel;
using namespace arma;


// Inside here there are 2 functions
//loglik_internal
//apply_bal_func_internal
//These need to be defined after
struct IIT_visit_neighbors : public Worker
{
  //// Data
  RVector<double> X_n;//State matrix
  const int bal_func; //Specified balancing function
  const double temperature;//Chosen temperature
  const double logpi_current; //log-probability of current state evaluated outside the loop
  const double Ma;
  const double Mb;
  RVector<double> output;
  const std::size_t dim_p; // dimension of the problem (and length of X columns)
  
  ////  Functions to transform data
  // arma::Col<double> convert_X(){
  //   RVector<double> tmp_X = X_n;
  //   arma::Col<double> VEC(tmp_X.begin(), dim_p, false,true);
  //   return VEC;
  // }
  
  arma::vec convert_X(){
    return arma::vec(X_n.begin(), dim_p, true);
  }
  
  
  //Declaring functions from the main script
  double loglik(const double Ma, const double Mb);
  double apply_bal_func(double x,const int bal_func);
  //// Main constructor
  IIT_visit_neighbors(
    NumericVector X_n_in,
    const int bal_func_in,
    const double temperature_in,
    const double logpi_current_in,
    const double Ma_in,
    const double Mb_in,
    NumericVector output_in,
    const size_t dim_p_in)://This binds the class members (defined above) to the constructor arguments
    X_n(X_n_in),
    bal_func(bal_func_in),
    temperature(temperature_in),
    logpi_current(logpi_current_in),
    Ma(Ma_in),
    Mb(Mb_in),
    output(output_in),
    dim_p(dim_p_in){}
  
  
  //// Operator
  void operator()(std::size_t begin, std::size_t end){
    //First transform all the inputs
    arma::Col<double> temp_X=convert_X(); //Only create a copy once
    // int dim_p_int = X.n_rows;
    for(std::size_t k = begin; k < end;k++){ // For for each neighbor
      double delta = 2.0 * (1.0 - 2.0 * temp_X(k));
      double copyMa=Ma; 
      double copyMb=Mb;
      // temp_X(k)=1-temp_X(k);//Switch the nth coordinate
      if (k < (dim_p/2)) {
        copyMa += delta;
      } else {
        copyMb += delta;
      }
      double mid_step=loglik(copyMa,copyMb)-logpi_current;
      // double mid_step=loglik(temp_X)-logpi_current;
      output[k]=apply_bal_func(mid_step*temperature,bal_func);
      //Reverse the coordinate
      // temp_X(k) = 1.0 - temp_X(k);
    }// End for loop
    
  }//End operator
};// End of worker to visit neighbors

struct IIT_visit_bounded : public Worker
{
  //// Data
  RVector<double> X_n;//State matrix
  const double temperature;//Chosen temperature
  const double logpi_current; //log-probability of current state evaluated outside the loop
  const double Ma;
  const double Mb;
  RVector<double> output;
  const std::size_t dim_p; // dimension of the problem (and length of X columns)
  double log_bound;
  int bal_func;
  
  ////  Functions to transform data
  // arma::Col<double> convert_X_bounded(){
  //   RVector<double> tmp_X = X_n;
  //   arma::Col<double> VEC(tmp_X.begin(), dim_p, false,true);
  //   return VEC;
  // }
  arma::vec convert_X_bounded(){
    return arma::vec(X_n.begin(), dim_p, true);
  }
  //Declaring functions from the main script
  double loglik(const double Ma, const double Mb);
  double apply_bal_func_bounded(double x,double log_bound,int bal_func);
  //// Main constructor
  IIT_visit_bounded(
    NumericVector X_n_in,
    const double temperature_in,
    const double logpi_current_in,
    const double Ma_in,
    const double Mb_in,
    NumericVector output_in,
    const size_t dim_p_in,
    double log_bound_in,
    int bal_func_in)://This binds the class members (defined above) to the constructor arguments
    X_n(X_n_in),
    temperature(temperature_in),
    logpi_current(logpi_current_in),
    Ma(Ma_in),
    Mb(Mb_in),
    output(output_in),
    dim_p(dim_p_in),
    log_bound(log_bound_in),
    bal_func(bal_func_in){}
  
  
  //// Operator
  void operator()(std::size_t begin, std::size_t end){
    //First transform all the inputs
    arma::Col<double> temp_X=convert_X_bounded(); //Only create a copy once
    // int dim_p_int = X.n_rows;
    for(std::size_t k = begin; k < end;k++){ // For for each neighbor
      double delta = 2.0 * (1.0 - 2.0 * temp_X(k));
      double copyMa=Ma; 
      double copyMb=Mb;
      // temp_X(k)=1-temp_X(k);//Switch the nth coordinate
      if (k < (dim_p/2)) {
        copyMa += delta;
      } else {
        copyMb += delta;
      }
      double mid_step=loglik(copyMa,copyMb)-logpi_current;
      // double mid_step=loglik(temp_X)-logpi_current;
      output[k]=apply_bal_func_bounded(mid_step*temperature,log_bound,bal_func);
      //Reverse the coordinate
      // temp_X(k) = 1.0 - temp_X(k);
    }// End for loop
    
  }//End operator
  
  
};// End of worker to visit neighbors


struct SumExp : public Worker
{   
  
  const RVector<double> X;// source vector
  double Z; // accumulated value
  
  // constructors
  SumExp(const NumericVector X) : X(X), Z(0) {}
  SumExp(const SumExp& sum, Split) : X(sum.X), Z(0) {}
  
  // accumulate just the element of the range I've been asked to
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      Z += std::exp(X[i]);
    }
  }// End of operator
  
  // join my value with that of another Sum
  void join(const SumExp& rhs) { 
    Z += rhs.Z; 
  }
};//End of worker to compute the Z factor by adding log-probs

struct GetMin : public Worker
{   
  const RVector<double> X;// input vector
  double min_value; // MIN value found
  std::size_t min_index; // Index of MIN value
  // constructors
  GetMin(const NumericVector X) : X(X), min_value(INFINITY),min_index(0) {}
  GetMin(const GetMin& min_cons, Split) : X(min_cons.X), min_value(INFINITY),min_index(0) {}
  
  // accumulate just the element of the range I've been asked to
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      if(X[i]<min_value){
        min_value=X[i];
        min_index=i;
      }
    }
  }// End of operator
  
  // join my value with that of another Sum
  void join(const GetMin& other) {
    if(other.min_value<min_value){
      min_value = other.min_value;
      min_index = other.min_index;
    }
  }
};//End of worker to find minimum of a vector

struct GetMax : public Worker
{   
  const RVector<double> X;// input vector
  double max_value; // MIN value found
  std::size_t max_index; // Index of MIN value
  // constructors
  GetMax(const NumericVector X) : X(X), max_value(-9999999),max_index(0) {}
  GetMax(const GetMax& max_cons, Split) : X(max_cons.X), max_value(-9999999),max_index(0) {}
  
  // accumulate just the element of the range I've been asked to
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      if(X[i]>max_value){
        max_value=X[i];
        max_index=i;
      }
    }
  }// End of operator
  
  // join my value with that of another Sum
  void join(const GetMax& other) {
    if(other.max_value>max_value){
      max_value = other.max_value;
      max_index = other.max_index;
    }
  }
};//End of worker to find maximum of a vector

struct GetMaxAbs : public Worker
{   
  const RVector<double> X;// input vector
  double max_value; // MIN value found
  std::size_t max_index; // Index of MIN value
  // constructors
  GetMaxAbs(const NumericVector X) : X(X), max_value(-9999999),max_index(0) {}
  GetMaxAbs(const GetMaxAbs& max_cons, Split) : X(max_cons.X), max_value(-9999999),max_index(0) {}
  
  // accumulate just the element of the range I've been asked to
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      double temp=abs(X[i]);
      if(temp>max_value){
        max_value=temp;
        max_index=i;
      }
    }
  }// End of operator
  
  // join my value with that of another Sum
  void join(const GetMaxAbs& other) {
    if(other.max_value>max_value){
      max_value = other.max_value;
      max_index = other.max_index;
    }
  }
};//End of worker to find maximum of a vector


#endif
