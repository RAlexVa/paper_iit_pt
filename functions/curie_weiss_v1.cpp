// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
using namespace Rcpp;
using namespace RcppParallel;
using namespace arma;

#include <ctime> 
#include "workers_cw_1.h"


////////// Other functions //////////

// Return maximum of 3 numbers
// [[Rcpp::export]]
double ret_max(double a,double b,double c){
  vec temp={a,b,c};
  return(max(temp));
}
// [[Rcpp::export]]
double ret_min(double a,double b,double c){
  vec temp={a,b,c};
  return(min(temp));
}
// Transform vector representation of base 2 into decimal representation
// [[Rcpp::export]]
int vec_to_num(vec X){
  int n=X.n_rows;
  int number=0;
  for(int i=0;i<n;i++){
    if(X(i)==1){
      number+=std::pow(2,i); 
    }
  }
  return number;
}
// Transform number in decimal base to vector in base 2 representation
// [[Rcpp::export]]
vec num_to_vec(int n, int d){
  vec X(d);
  X.zeros();
  int temp;
  if((n<0) | (n>=std::pow(2,d))){
    Rcpp::Rcout <<"Error, number bigger than dimension " << std::endl;
    return(X);
  }else{
    for(int i=0;i<d;i++){
      // Rcpp::Rcout <<"iteration: " <<i<< std::endl;
      temp=n % 2;
      X(i)=temp;
      if(temp==1){n = (n-1)/2;}
      if(temp==0){n=n/2;}
    }
  }
  return(X);
}
// [[Rcpp::export]]
arma::Mat<double> initializeRandom(const int num_rows,const int num_cols, const double prob) {
  
  // Initialize a matrix with random values between 0 and 1
  arma::mat A(num_rows, num_cols,fill::randu);
  
  // Threshold the random values to 0 or 1
  A = arma::conv_to<arma::Mat<double>>::from(A > prob);
  
  return(A);
}

// [[Rcpp::export]]
arma::Col<double> Random_modes(const int num_rows,const int num_cols, const mat mode_matrix) {
  arma::vec chosen_modes(num_cols,fill::zeros);
  int number_modes=mode_matrix.n_cols;
  for(int r=0;r<num_cols;r++){
    // double rand_mode=number_modes*randu();
    // int choose_mode=rand_mode*1;
    int choose_mode = arma::randi<int>(arma::distr_param(0, number_modes-1));
    
    chosen_modes(r)=choose_mode;
  }
  return(chosen_modes);
}



// Compare two vectors
// [[Rcpp::export]]
bool CompareVectors(const vec& v1, const vec& v2) {
  // Check if the vectors have the same size
  if (v1.n_elem != v2.n_elem) {
    return false;
  }
  
  // Compare each element of the vectors
  for (uword i = 0; i < v1.n_elem; ++i) {
    if (v1(i) != v2(i)) {
      return false;
    }
  }
  // If all elements are the same, return true
  return true;
}
// [[Rcpp::export]]
int L1_distance(const vec& v1, const vec& v2) {
  // Check if the vectors have the same size
  if (v1.n_elem != v2.n_elem) {
    Rcpp::Rcout <<"Vectors are not the same size" << std::endl;
    return -1;
  }else{
    int dist=sum(abs(v1-v2));
    return dist;
  }
}

////////// Balancing functions //////////
///// List of balancing functions that apply to log-likelihoods
double bf_sq(double x){
  return x/2;
}
double bf_min(double x){
  double result;
  if(x<0){
    result = x;
  }else{
    result = 0;
  }
  return result;
}
//// Bounded balancing function based on sqrt 
double bound_sq(double x, double log_gamma){
  double temp1=x/2-log_gamma;
  return ret_min(temp1,x,0);
}
///// Functions to call balancing functions inside other functions
//This function we don't export to R because it generates errors
double invoke(double x, double (*func)(double)) {
  return func(x);
}
double bal_func(double x,String chosen){
  if (chosen == "sq") {
    return invoke(x, &bf_sq);
  } else if (chosen == "min") {
    return invoke(x, &bf_min);
  } else {
    Rcpp::Rcout <<"Name of the balancing function does exist!" << std::endl;
    return 0; // Default return for unknown operation
  }
}
double apply_bal_func(double x,const int chosen){
  if (chosen == 2) {
    return invoke(x, &bf_sq);
  } else if (chosen == 1) {
    return invoke(x, &bf_min);
  } else {
    Rcpp::Rcout <<"The balancing function does exist!" << std::endl;
    return -1000; // Default return for unknown operation
  }
}
double apply_bal_func_bounded(double x,double log_bound,int bal_func){
  if(bal_func==1){
    return bf_min(x);//Apply min balancing function ignoring the log-bound
  }else   if(bal_func==2){
    return bound_sq(x,log_bound); 
  }else{
    Rcpp::Rcout <<" The balancing function is incorrect (apply_bal_func_bounded), returning 0"<< std::endl;
    return 0;
  }
}

/////////////////// Parameters for likelihood
constexpr arma::uword n = 1000;   // spins per block
constexpr double nd = 1000.0;   // spins per block
constexpr double beta_loglik = 1.5, J = 1.0;
constexpr double K = -9.1877e-5, ha = 3.4821e-4, hb = 1.9063e-4;

// Block magnetizations: M = 2 * (number of ones) - n

void update_weight(const double Ma,const double Mb,const double new_weight, arma::vec& weights) {

  int index = 2 * (Ma < 0) + (Mb < 0);
  // + + corresponds to 0
  // + - corresponds to 1
  // - + corresponds to 2
  // - - corresponds to 3
  weights(index) += new_weight;
}

void update_magnetization(const std::size_t coord, const Rcpp::NumericVector& current_X, const int temp_replica,arma::vec& Ma, arma::vec& Mb) {

  double delta = 2.0 * (1.0 - 2.0 * current_X(coord));

  if (coord < n) {
    Ma(temp_replica) += delta;
  } else {
    Mb(temp_replica) += delta;
  }
}
// 
// void update_weight(NumericVector& X,const double new_weight, arma::vec& weights) {
//   double t_Ma = 0.0;
//   double t_Mb = 0.0;
//   //Compute the Ma and Mb based on 0 and 1
//   for (int i = 0; i < n; i++) {t_Ma += X(i);}
//   for (int i = n; i < 2*n; i++) {t_Mb += X(i);}
//   //Transform them based on -1 and +1
//   double Ma = 2.0 * t_Ma - nd;
//   double Mb = 2.0 * t_Mb - nd;
//   //Identify index based on magnetization
//   int index = 2 * (Ma < 0) + (Mb < 0);
//   // + + corresponds to 0
//   // + - corresponds to 1
//   // - + corresponds to 2
//   // - - corresponds to 3
//   weights(index) += new_weight;
// }


// [[Rcpp::export]]
double loglik_woM(const arma::vec& X)
{
  double t_Ma = 0.0;
  double t_Mb = 0.0;
  //Compute the Ma and Mb based on 0 and 1
  for (int i = 0; i < n; i++) {t_Ma += X(i);}
  for (int i = n; i < 2*n; i++) {t_Mb += X(i);}
  //Transform them based on -1 and +1
  double Ma = 2.0 * t_Ma - nd;
  double Mb = 2.0 * t_Mb - nd;

  return beta_loglik * (J * (Ma * Ma + Mb * Mb - 2.0 * nd) / (2.0 * nd)
                          + (K * Ma * Mb / nd) + ha * Ma + hb * Mb);
}

double loglik(const arma::vec& x, const double Ma, const double Mb)
{
  return beta_loglik * (J * (Ma * Ma + Mb * Mb - 2.0 * nd) / (2.0 * nd)
                          + (K * Ma * Mb / nd) + ha * Ma + hb * Mb);
}

// [[Rcpp::export]]
double loglik_R(NumericVector& X, const double Ma, const double Mb){
  // int dim_x = X.length();
  // arma::Col<double> VEC(dim_x);
  // //We don't actually use X in the likelihood, everything is with Ma and Mb
  // for(int r=0;r<dim_x;r++){//For loop for rows
  //   VEC(r)=X(r);
  // }
  return(loglik({},Ma,Mb));
}

// double loglik_R(NumericVector& X){
//   int dim_x = X.length();
//   arma::Col<double> VEC(dim_x);
//   //We don't actually use X in the likelihood, everything is with Ma and Mb
//   for(int r=0;r<dim_x;r++){//For loop for rows
//     VEC(r)=X(r);
//   }
//   return(loglik(VEC));
// }

// [[Rcpp::export]]
arma::vec measurement_iterations(int n, int m) {
  //n is total number of iterations 
  //m is number of measurements
  if (m < 1){
    throw std::invalid_argument("Require 1 <= measurments <= total iterations");
  }
  if(m >= n){arma::vec output=regspace(0,n-1);return output;}
  
  if (m == 1){return {nd};}
  
  arma::vec iterations(m);
  
  iterations(0) = 1;
  iterations(m-1) = n-1;
  
  for (int i = 1; i < m - 1; i++) {
    
    int proposed = std::round(
      std::pow(static_cast<double>(n-1),
               static_cast<double>(i) / (m - 1))
    );
    
    // Avoid duplicates
    int lower = iterations(i - 1) + 1;
    
    // Leave enough iterations for remaining measurements
    int upper = n-1 - (m - 1 - i);
    
    iterations(i) = std::min(upper, std::max(lower, proposed));
  }
  
  return iterations;
}

///Definition of functions for the workers
double IIT_visit_neighbors::loglik(const arma::vec& X, const double Ma, const double Mb){
  return ::loglik(X,Ma,Mb);
}

double IIT_visit_neighbors::apply_bal_func(double x,const int bal_func){
  return ::apply_bal_func(x,bal_func);
}

double IIT_visit_bounded::loglik(const arma::vec& X, const double Ma, const double Mb){
  return ::loglik(X,Ma,Mb);
}

double IIT_visit_bounded::apply_bal_func_bounded(double x,double log_bound,int bal_func){
  return ::apply_bal_func_bounded(x,log_bound,bal_func);
}


///// Update function that is not rejection free
// [[Rcpp::export]]
List single_step_update(NumericVector currentX, const double Ma, const double Mb,int p, int bal_func, double current_temp, double current_log_bound){
  NumericVector newX=clone(currentX);
  
  double current_loglik=loglik_R(currentX,Ma,Mb);
  double rand_val = arma::randu(); // Random value in [0, 1)
  int random_neighbor = static_cast<arma::uword>(rand_val * p); // Scale to [0, p) and cast to int
  
  //Check delta for current state, chosen coordinate
  double delta = 2.0 * (1.0 - 2.0 * currentX(random_neighbor));
  double copyMa=Ma;
  double copyMb=Mb;
  if (random_neighbor < n) {
    copyMa += delta;
  } else {
    copyMb += delta;
  }
  
  newX(random_neighbor) = 1-newX(random_neighbor); // Update coordinate
  //Update Ma,Mb
  double new_loglik=loglik_R(newX,copyMa,copyMb);
  
  double logratio_probs = current_temp*(new_loglik - current_loglik);
  
  bool success_jump=false;
  
  // Apply the corresponding balancing function
  double jump_logprob=0;
  if(bal_func==1){//Using MIN bal_fun (Traditional Metropolis algorithm)
    jump_logprob=bf_min(logratio_probs);
  }else if(bal_func==2){//Using bounded Sqrt root 
    jump_logprob=bound_sq(logratio_probs, current_log_bound);
  }else{
    Rcpp::Rcout <<"The chosen balancing function is not correct"<< std::endl;
    jump_logprob=-10000;
  }
  double rand_jump = arma::randu();
  if(log(rand_jump)<jump_logprob){//We jumped to the new state
    success_jump=true;
  }else{//If we reject the jump
    // newX = clone(currentX);//We stay in the same state
  }
  
  List ret_single_step;
  ret_single_step["jump"]=success_jump;
  ret_single_step["coord"]=random_neighbor;
  ret_single_step["ratio_probs"]=logratio_probs;
  
  return ret_single_step;
}

//// In V1 we use the stored Ma and Mb to compute likelihood
//Which is faster than computing from sracth using X
////////// Code for Parallel Tempering simulations //////////
// [[Rcpp::export]]
List PT_IIT_sim(int p,int startsim,int endsim, int numiter, int iterswap,int burn_in, vec temp, int bal_func, bool bias_fix,const std::string& filename,int num_states_visited,const std::vector<int>& starting_coord, double theta, int num_modes, bool first_replica, int matrix_id, bool check_dist_modes){
  //Redefine p to be exactly 2k
  p = 2 * n;
  int counter_debug=0;
  //// Initialize variables to use in the code
  int T=temp.n_rows; // Count number of temperatures
  double J=double(T)-1;//Number of temperatures minus 1, used in swap loops
  int total_sim = (endsim-startsim+1); //Count total number of simulations
  int total_swaps=trunc(numiter/iterswap);
  List output; // To store output of the update function
  // double Z; // To store Z factor of update function
  int swap_count; //to keep track of even-odd swaps
  double current_temp; // to temporarily store the temperature
  //// Initialize arrays to store information
  // mat X(p,T); // To store the current state of the joint chain, as many rows as neighbors, as many columns as temperatures
  NumericMatrix X(p,T);
  NumericMatrix initialX(p,T);
  vec index_process(T);   //Initialize index process vector
  mat ind_pro_hist(total_swaps * total_sim + 1,T); //To store evolution of index process
  // int max_num=pow(2,p);
  
  
  vec swap_total(J);
  vec swap_success(J);
  mat swap_rate(total_sim,J);
  ////Variables to update index process
  vec epsilon_indic(T); //Vector that indicates if the entry of the index process is proposed to change
  vec prop_swap(T); //vector to indicate a proposed swap
  vec do_swap(T); //vector to indicate actually perform a swap
  vec resulting_swap(T);//Vector to update the index process
  vec ppp; //To store the probability of replica swap
  //// Variables to perform the replica swap
  double swap_prob;
  NumericVector Xtemp_from(p);//vec Xtemp_from(p);
  NumericVector Xtemp_to(p);//vec Xtemp_to(p);
  // Variables to register visits to high probability states
  //Number of states to keep track
  // mat iter_to_visit(num_states_visited,total_sim);
  // mat loglikelihood_visited(num_states_visited,total_sim);
  // loglikelihood_visited.fill(-10000);//Initialize a very negative loglikelihood
  // cube states_visited(p,num_states_visited,total_sim,fill::zeros);
  Rcpp::Rcout <<"p= "<<p<<" num_states_visited= "<<num_states_visited<<" total_sim= "<<total_sim<< std::endl;
  // mat modes_visited(numiter * total_sim,T);//Matrix to store the modes visited and temperature
  const std::size_t dim_size = static_cast <size_t> (p); 
  // Rcpp::Rcout <<"OK "<<counter_debug<< std::endl;counter_debug++;
  // const std::size_t number_modes = static_cast <size_t> (num_modes); 
  ///// Matrix to store estimated weights of the modes.
  //This is only for 1 simulation
  int number_measurements=5;//50000;
  int total_iter=numiter+burn_in;
  arma::vec iter_to_measure=measurement_iterations(total_iter,number_measurements);
  
  arma::mat measured_weight_modes(number_measurements,4);
  arma::vec time_weight_modes(number_measurements);
  arma::vec current_weight_modes(4,fill::zeros);
  
  
  std::vector<double> time_taken(total_sim); // vector to store the seconds each process took
  //// Start the loop for all simulations

  for(int s=0;s<total_sim;s++){
    if(s>0){
      Rcpp::Rcout << "This code only considers 1 simulation, not more." << std::endl;
      break;
    }
    for(int i=0;i<T;i++){ // Reset index process vector at the start of each simulation
      index_process.row(i)=i;
    }
    ind_pro_hist.row(0)=index_process.t(); // First entry of the index process
    swap_count=0; //Reset swap count
    
    // X=initializeMatrix(starting_coord,p,T);//Reset the starting point of all chains
    // double ppm=randu();
    arma::Mat<double> inter_mat(p,T);
    //Initialize random state
    inter_mat=initializeRandom(p,T,0.4);
    //p rows is the dimension of the space, T columns is the number of temperatures or replicas, 0.4 is the proportion of 1s
    X=Rcpp::wrap(inter_mat);
    initialX=clone(X);
    //Initialize Ma and Mb for all the initial states
    
    arma::vec Ma(T, arma::fill::zeros);
    arma::vec Mb(T, arma::fill::zeros);
    
    for (int r = 0; r < T; r++) {
      
      double t_Ma = 0.0;
      double t_Mb = 0.0;
      
      for (arma::uword i = 0; i < n; i++) {
        t_Ma += X(i, r);
      }
      
      for (arma::uword i = n; i < p; i++) {
        t_Mb += X(i, r);
      }
      
      Ma(r) = 2.0 * t_Ma - nd;
      Mb(r) = 2.0 * t_Mb - nd;
    }
    double current_Ma;
    double current_Mb;
    //Get the sum for Ma and Mb for the initial state
    
    Rcpp::Rcout << "Initial Ma: \n" << Ma << "\n initial Mb: \n" << Mb << std::endl;
    
    //Initialize a counter for the next measure
    arma::uword next_measure = 0;
    
    swap_total.zeros();
    swap_success.zeros();
    // Start time tracking
    std::clock_t start = std::clock(); // Start timer for simulation s
    //// Start loop for burn_in period
    for(int i=0;i<burn_in;i++){
      if (i % 10000 == 1) {Rcpp::Rcout << "PT-IIT Simulation: " << s+startsim << " Burn_in period, iteration: " << i << std::endl;}
      // if (i % 10 == 1) {Rcpp::Rcout << "PT-IIT Simulation: " << s+startsim << " Burn_in period, iteration: " << i << std::endl;}
      
      // Rcpp::Rcout << "PT-IIT Simulation: " << s+startsim << " Burn_in period, iteration: " << i << std::endl;
      for(int replica=0;replica<T;replica++){//For loop for replica update
        // Rcpp::Rcout << "PT-IIT replica: " << replica << " Burn_in period, iteration: " << i << std::endl;
        int temperature_index=index_process(replica);
        current_temp=temp(temperature_index);
        
        NumericVector output_current_X(p);
        NumericVector current_X=X(_,replica);
        
        current_Ma=Ma(replica);
        current_Mb=Mb(replica);
        double logpi_current=loglik(current_X,current_Ma,current_Mb);
        // double logpi_current=loglik_R(current_X);
        IIT_visit_neighbors visit_current_X(current_X,
                                            bal_func,
                                            current_temp,
                                            logpi_current,
                                            current_Ma,
                                            current_Mb,
                                            output_current_X,
                                            dim_size);
        
        // visit_current_X(0, dim_size);//For without parallelization
        parallelFor(0,dim_size,visit_current_X);//Apply ParallelFor
        ////Sample Proportionally to choose the new state
        //Get random uniforms
        arma::Col<double> u_random(p,fill::randu);
        NumericVector u=Rcpp::wrap(u_random);
        //Compute the needed values
        NumericVector choose_min=log(-log(u)) - (output_current_X);
        //Find the index of the minimum entry
        GetMin min_coord(choose_min);
        parallelReduce(0,dim_size,min_coord);
        if(current_temp==1.0){//Measure weight only for the replica with temperature 1
          SumExp get_sum(output_current_X);
          parallelReduce(0,dim_size,get_sum);
          double new_weight=p/get_sum.Z; //This is 1/Z
          
          //Update the weight of the current state, hence current magnetization
          update_weight(current_Ma,current_Mb,new_weight, current_weight_modes);
          // update_weight(current_X,new_weight, current_weight_modes);
          //Check if we need to store the current weights
          if(i==iter_to_measure(next_measure)){
            //Store current weight
            measured_weight_modes.row(next_measure)=current_weight_modes.t();
            //check time
            std::clock_t time_find_mode = std::clock();
            double secs_find_mode = static_cast<double>(time_find_mode - start) / CLOCKS_PER_SEC;
            //store time
            time_weight_modes(next_measure)=secs_find_mode;
            //update next_measure
            next_measure++;
          }
        }
        //Update the values for Ma or Mb (i.e. the magnetization) considering the coordinate that will be flipped
        // update_magnetization(const int coord, const Rcpp::NumericVector& current_X, const int temp_replica,double& Ma, double& Mb)
        update_magnetization(min_coord.min_index,current_X,replica,Ma,Mb);
        //Swap that coordinate
        X(min_coord.min_index,replica)=1-X(min_coord.min_index,replica);
      }
      //End replica update in burn-in period
      // Rcpp::Rcout << "PT-IIT Simulation: " << s+startsim << " Burn_in period, finish replica update. iteration: " << i << std::endl;
      //In the burn-in period we don't modify the index process
      //Just directly swap replicas
      //This way when the simulation starts after burn-in period starts we have the original starting index process
      //Start replica swap in burn-in period
      if ((i+1) % iterswap == 0){
        swap_count+=1;
        int starting=swap_count%2;
        for(int t=starting;t<J;t+=2){// For loop that runs over temperature indexes to swap
          
          Xtemp_from=X(_,t);
          Xtemp_to=X(_,t+1);
          
          double Ma_from=Ma(t);
          double Ma_to=Ma(t+1);
          double Mb_from=Mb(t);
          double Mb_to=Mb(t+1);
          
          double loglik_from=loglik_R(Xtemp_from,Ma_from,Mb_from);
          double loglik_to=loglik_R(Xtemp_to,Ma_to,Mb_to);
          
          //// Optional Computation of Z factors to correct bias
          double Z_fact_correc=1;//to temporarily store Z_factor correction
          if(bias_fix){
            //Declare vector to store info of visiting neighbors
            NumericVector output_Z_v11(p); 
            NumericVector output_Z_v22(p); 
            NumericVector output_Z_v12(p); 
            NumericVector output_Z_v21(p); 
            
            //// Declare constructor to visit all neighbors
            IIT_visit_neighbors Z_v11(Xtemp_from,
                                      bal_func,
                                      temp(t),
                                      loglik_from,
                                      Ma_from,//This is the info of Xtemp_from
                                      Mb_from,//This is the info of Xtemp_from
                                      output_Z_v11,
                                      dim_size);
            IIT_visit_neighbors Z_v22(Xtemp_to,
                                      bal_func,
                                      temp(t+1),
                                      loglik_to,
                                      Ma_to,//This is the info of Xtemp_to
                                      Mb_to,//This is the info of Xtemp_to
                                      output_Z_v22,
                                      dim_size);
            IIT_visit_neighbors Z_v12(Xtemp_from,
                                      bal_func,
                                      temp(t+1),
                                      loglik_from,
                                      Ma_from,//This is the info of Xtemp_from
                                      Mb_from,//This is the info of Xtemp_from
                                      output_Z_v12,
                                      dim_size);
            IIT_visit_neighbors Z_v21(Xtemp_to,
                                      bal_func,
                                      temp(t),
                                      loglik_to,
                                      Ma_to,//This is the info of Xtemp_to
                                      Mb_to,//This is the info of Xtemp_to
                                      output_Z_v21,
                                      dim_size);
            //// Apply ParallelFor
            parallelFor(0,dim_size,Z_v11);
            parallelFor(0,dim_size,Z_v22);
            parallelFor(0,dim_size,Z_v12);
            parallelFor(0,dim_size,Z_v21);
            //// Declare constructor to add log-probabilities
            SumExp sum_Z11(output_Z_v11);
            SumExp sum_Z22(output_Z_v22);
            SumExp sum_Z12(output_Z_v12);
            SumExp sum_Z21(output_Z_v21);
            //// Get the sum of probabilities
            parallelReduce(0,dim_size,sum_Z11);
            parallelReduce(0,dim_size,sum_Z22);
            parallelReduce(0,dim_size,sum_Z12);
            parallelReduce(0,dim_size,sum_Z21);
            //Compute correction factor
            Z_fact_correc=(sum_Z12.Z*sum_Z21.Z)/(sum_Z11.Z*sum_Z22.Z);
          }//Finish IF bias_fix
          //// Computing swap probability
          swap_prob=(temp(t)-temp(t+1))*(loglik_to - loglik_from); 
          swap_prob=Z_fact_correc*exp(swap_prob);
          // Rcpp::Rcout <<"Swap prob "<< swap_prob << std::endl;
          ppp=Rcpp::runif(1);
          if(ppp(0)<swap_prob){//In case the swap is accepted
            //Swap vectors in the matrix X
            for(int coord=0;coord<p;coord++){
              X(coord,t+1)=Xtemp_from[coord];
              X(coord,t)=Xtemp_to[coord];
              //If using Ma and Mb we should swap them as well here
              Ma(t)=Ma_to;
              Ma(t+1)=Ma_from;
              Mb(t)=Mb_to;
              Mb(t+1)=Mb_from;
            }
            // X.col(t+1)=Xtemp_from;
            // X.col(t)=Xtemp_to;
          }//In case a swap is accepted
        }//Finish loop to swap many replicas
      }//Finish IF for replica swap
    }// Finish burn-in period
    
    /////////////////////// Finish burn-in period
    swap_count=0; //Reset swap count
    
    
    //// Start the loop for all iterations in simulation s
    for(int i=burn_in;i<total_iter;i++){
      if (i % 10000 == 1) {Rcpp::Rcout << "PT-IIT Simulation: " << s+startsim << " Iteration: " << i << std::endl;}
      // if (i % 10 == 1) {Rcpp::Rcout << "PT-IIT Simulation: " << s+startsim << " Iteration: " << i << std::endl;}
      
      // Rcpp::Rcout << "State X:\n " <<X << std::endl;
      for(int replica=0;replica<T;replica++){//For loop for replicas
        int temperature_index=index_process(replica);
        current_temp=temp(temperature_index);// Extract temperature of the replica
        
        NumericVector output_current_X(p);
        NumericVector current_X=X(_,replica);
        current_Ma=Ma(replica);
        current_Mb=Mb(replica);
        double logpi_current=loglik(current_X,current_Ma,current_Mb);
        // double logpi_current=loglik_R(current_X);
        
        IIT_visit_neighbors visit_current_X(current_X,
                                            bal_func,
                                            current_temp,
                                            logpi_current,
                                            current_Ma,
                                            current_Mb,
                                            output_current_X,
                                            dim_size);
        parallelFor(0,dim_size,visit_current_X);//Apply ParallelFor
        
        ////Sample Proportionally
        //Get random uniforms
        arma::Col<double> u_random(p,fill::randu);
        NumericVector u=Rcpp::wrap(u_random);
        //Compute the needed values
        NumericVector choose_min=log(-log(u)) - (output_current_X);
        //Find the index of the minimum entry
        GetMin min_coord(choose_min);
        parallelReduce(0,dim_size,min_coord);
        
        
        if(current_temp==1.0){//Measure weight only for the replica with temperature 1
          SumExp get_sum(output_current_X);
          parallelReduce(0,dim_size,get_sum);
          double new_weight=p/get_sum.Z; //This is 1/Z
          
          //Update the weight of the current state, hence current magnetization
          update_weight(current_Ma,current_Mb,new_weight, current_weight_modes);
          // update_weight(current_X,new_weight, current_weight_modes);
          //Check if we need to store the current weights
          if(i==iter_to_measure(next_measure)){
            //Store current weight
            measured_weight_modes.row(next_measure)=current_weight_modes.t();
            //check time
            std::clock_t time_find_mode = std::clock();
            double secs_find_mode = static_cast<double>(time_find_mode - start) / CLOCKS_PER_SEC;
            //store time
            time_weight_modes(next_measure)=secs_find_mode;
            //update next_measure
            next_measure++;
          }
        }
        
        //Update the values for Ma or Mb (i.e. the magnetization) considering the coordinate that will be flipped
        // update_magnetization(const int coord, const Rcpp::NumericVector& current_X, const int temp_replica,double& Ma, double& Mb) 
        update_magnetization(min_coord.min_index,current_X,replica,Ma,Mb);
        
        //Swap that coordinate
        X(min_coord.min_index,replica)=1-X(min_coord.min_index,replica);
        // X.col(replica)=vec(output(0)); //Update current state of the chain
      }//End loop to update replicas
      
      //// Start replica swap process
      if ((i+1) % iterswap == 0){
        swap_count+=1;//Increase the count of swaps
        // Rcpp::Rcout << "Trying swap: " << swap_count << std::endl;
        epsilon_indic.fill(-1); //Epsilon indic starts as -1
        prop_swap.zeros();
        do_swap.zeros();
        //Try a replica swap every iterswap number of iterations
        //We're doing non-reversible parallel tempering
        int starting=swap_count%2; // Detect if it's even or odd
        // Rcpp::Rcout <<"Trying replica swap "<<swap_count<<" start: "<<starting <<" at iteration: "<< i << std::endl;
        for(int t=starting;t<J;t+=2){// For loop that runs over temperature indexes to swap
          swap_total(t)+=1;//Increase the count of tried swaps
          epsilon_indic.elem(find(index_process==t)).ones();
          prop_swap.elem(find(index_process==t)).ones(); //we swap temperature t
          prop_swap.elem(find(index_process==t+1)).ones(); //With t+1
          //Compute swap probability
          // Xtemp_from=Rcpp::wrap(X.cols(find(index_process==t)));
          // Xtemp_to=Rcpp::wrap(X.cols(find(index_process==t+1)));
          auto find_t = std::find(index_process.begin(), index_process.end(), t);
          auto find_t_1 = std::find(index_process.begin(), index_process.end(), t+1);
          size_t index_t=std::distance(index_process.begin(), find_t);
          size_t index_t_1=std::distance(index_process.begin(), find_t_1);
          Xtemp_from=X(_,index_t);
          Xtemp_to=X(_,index_t_1);
          
          double Ma_from=Ma(index_t);
          double Ma_to=Ma(index_t_1);
          double Mb_from=Mb(index_t);
          double Mb_to=Mb(index_t_1);
          
          double loglik_from=loglik_R(Xtemp_from,Ma_from,Mb_from);
          double loglik_to=loglik_R(Xtemp_to,Ma_to,Mb_to);
          
          //// Optional Computation of Z factors to correct bias
          double Z_fact_correc=1;//to temporarily store Z_factor correction
          if(bias_fix){
            //Declare vector to store info of visiting neighbors
            NumericVector output_Z_v11(p); 
            NumericVector output_Z_v22(p); 
            NumericVector output_Z_v12(p); 
            NumericVector output_Z_v21(p); 
            //// Declare constructor to visit all neighbors
            IIT_visit_neighbors Z_v11(Xtemp_from,
                                      bal_func,
                                      temp(t),
                                      loglik_from,
                                      Ma_from,//This is the info of Xtemp_from
                                      Mb_from,//This is the info of Xtemp_from
                                      output_Z_v11,
                                      dim_size);
            IIT_visit_neighbors Z_v22(Xtemp_to,
                                      bal_func,
                                      temp(t+1),
                                      loglik_to,
                                      Ma_to,//This is the info of Xtemp_to
                                      Mb_to,//This is the info of Xtemp_to
                                      output_Z_v22,
                                      dim_size);
            IIT_visit_neighbors Z_v12(Xtemp_from,
                                      bal_func,
                                      temp(t+1),
                                      loglik_from,
                                      Ma_from,//This is the info of Xtemp_from
                                      Mb_from,//This is the info of Xtemp_from
                                      output_Z_v12,
                                      dim_size);
            IIT_visit_neighbors Z_v21(Xtemp_to,
                                      bal_func,
                                      temp(t),
                                      loglik_to,
                                      Ma_to,//This is the info of Xtemp_to
                                      Mb_to,//This is the info of Xtemp_to
                                      output_Z_v21,
                                      dim_size);
            //// Apply ParallelFor
            parallelFor(0,dim_size,Z_v11);
            parallelFor(0,dim_size,Z_v22);
            parallelFor(0,dim_size,Z_v12);
            parallelFor(0,dim_size,Z_v21);
            
            //// Declare constructor to add log-probabilities
            SumExp sum_Z11(output_Z_v11);
            SumExp sum_Z22(output_Z_v22);
            SumExp sum_Z12(output_Z_v12);
            SumExp sum_Z21(output_Z_v21);
            //// Get the sum of probabilities
            parallelReduce(0,dim_size,sum_Z11);
            parallelReduce(0,dim_size,sum_Z22);
            parallelReduce(0,dim_size,sum_Z12);
            parallelReduce(0,dim_size,sum_Z21);
            // Rcpp::Rcout <<"Finish parallel steps swap: "<<swap_count<< std::endl; 
            Z_fact_correc=(sum_Z12.Z*sum_Z21.Z)/(sum_Z11.Z*sum_Z22.Z);
            // Rcpp::Rcout <<"Correction factors: "<< sum_Z12.Z <<","<< sum_Z21.Z<<","<<sum_Z11.Z <<","<<sum_Z22.Z << std::endl;
            
          }
          //// Computing swap probability
          swap_prob=(temp(t)-temp(t+1))*(loglik_to - loglik_from); 
          // Rcpp::Rcout <<"Correction factor: "<< Z_fact_correc << std::endl;
          // Rcpp::Rcout <<"Swap prob: "<< swap_prob << std::endl;
          swap_prob=Z_fact_correc*exp(swap_prob);
          ppp=Rcpp::runif(1);
          
          if(ppp(0)<swap_prob){//In case the swap is accepted
            swap_success(t)+=1;//Increase the number of successful swaps of temp t
            // Rcpp::Rcout <<"Accepted swap: " <<swap_count<< std::endl;
            do_swap.elem(find(index_process==t)).ones();
            do_swap.elem(find(index_process==t+1)).ones();
          }
        }
        resulting_swap=epsilon_indic % prop_swap % do_swap;
        // Rcpp::Rcout <<"Resulting swap "<< resulting_swap << std::endl;
        index_process+=resulting_swap;
        // Rcpp::Rcout <<"New index process:\n "<< index_process << std::endl;
        ind_pro_hist.row((s*total_swaps)+swap_count)=index_process.t();
        // Rcpp::Rcout <<"Store index process " << std::endl;
      }//End of replica swap process
      
    }// End loop of iterations
    //Print distances to modes after each simulation finishes
    
    std::clock_t end_time = std::clock(); // Stop timer
    // Calculate the time taken in seconds
    double duration = static_cast<double>(end_time - start) / CLOCKS_PER_SEC;
    time_taken[s] = duration;
    // Store result of the simulation
    vec temp_rate=swap_success / swap_total;
    swap_rate.row(s)=temp_rate.t();
    // Rcpp::Rcout << "Index Process:\n " <<index_process << std::endl;
    // Rcpp::Rcout << "State X:\n " <<X << std::endl;
    // Rcpp::Rcout <<"Final state "<< X << std::endl;
    //Store the distance and time of visiting modes in the FULL cube
  }//End loop simulations
  
  List ret;
  ret["ip"]=ind_pro_hist;
  ret["swap_rate"]=swap_rate;
  ret["time_taken"]=time_taken;
  ret["initial_X"]=initialX;
  ret["iter_to_measure"]=iter_to_measure;
  ret["measured_weight_modes"]=measured_weight_modes;
  ret["time_weight_modes"]=time_weight_modes;
  // ret[""]=;
  
  
  // ret["distance_origin"]=full_distance_origin;
  return ret;
}







