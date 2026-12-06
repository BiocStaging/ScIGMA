// Copied from COMPASS (https://github.com/cbg-ethz/COMPASS, commit 8238988,
// GPL-3), Sollier et al. 2023, doi:10.1038/s41467-023-40378-8.
// Modified for ScIGMA, 2026: see inst/COPYRIGHTS.

#include <Rcpp.h>
#include <random>
#include "Random.h"
#include <algorithm>
#include <cfloat>
#include <fstream>
#include <iostream>
#include <string>

#include "Inference.h"
#include "Structures.h"

#include <assert.h>

extern int n_loci;
extern int n_regions;
extern Data data;
extern Params parameters;

Inference::Inference(std::string name, double temperature, int index):
        cache_scores{new Scores()},
        t{cache_scores,false},
        t_prime{t},
        best_tree{t},
        tree_name{name},
        max_temperature{temperature},
        index(index)
    {

    // Weight of each MCMC move (does not have to be normalized)
    move_weights = {
        1,      // Prune and reattach
        0.5,    // Swap node labels
        1,      // Move mutation
        2,      // Split/merge node
        3,      // Add/Remove CNA
        1,      // Move CNA
        0.5,    // Merge or duplicate CNA
        1,      // Exchange Loss/CNLOH
        1     // Change alleles affected by CNA
    };
    allow_diff_dropoutrates = true;
}

Inference::~Inference(){
    delete cache_scores;
}

void Inference::set_progress(const std::string& path){
    progress_path = path;
}

void Inference::write_progress(int phase, int step, int total, bool done){
    if (progress_path.empty()) return;
    std::ofstream out(progress_path, std::ios::trunc);
    if (!out) return;
    if (done) out << "done" << std::endl;
    else out << phase << " " << step << " " << total << std::endl;
}

Tree Inference::find_best_tree(bool use_CNA, int nb_steps, int burn_in){

    //First, find the best tree without CNA.
    #pragma omp critical
    {
        if (index>=0) Rcpp::Rcout<<"Chain "<<std::to_string(index)<< ": Starting first phase (finding the best tree without CNA)."<<std::endl;
        else Rcpp::Rcout<<"Starting first phase (finding the best tree without CNA)."<<std::endl;
    }
    mcmc(false, nb_steps,burn_in);
    if (!use_CNA){
        if (tree_name!="") best_tree.to_dot(tree_name+".gv",false);
        write_progress(0, 0, 0, true);
        return best_tree;
    }

    best_tree.select_regions(index); 
    if (!best_tree.contains_candidate_regions()){
        //If cannot find candidate regions which might contain a CNV (or if not cells are attached to the root), return now
        if (tree_name!="") best_tree.to_dot(tree_name+".gv",false);
        write_progress(0, 0, 0, true);
        return best_tree;
    }
    

    if (tree_name!="") best_tree.to_dot(tree_name+"_noCNV.gv",false);
    // Find best tree with CNA
    #pragma omp critical
    {
        if (index>=0) Rcpp::Rcout<<"Chain "<<std::to_string(index)<< ": Starting second phase (finding the best tree with CNA)."<<std::endl;
        else Rcpp::Rcout<<"Starting second phase (finding the best tree with CNA)."<<std::endl;
    }
    best_tree.allow_CNA();
    t = best_tree;
    t_prime = t;
    mcmc(true, nb_steps,0);
    if (tree_name!="") best_tree.to_dot(tree_name+".gv",false);

    write_progress(0, 0, 0, true);
    return best_tree;
}

void Inference::mcmc(bool use_CNA, int nb_steps,int burn_in){
    best_tree = t;
    double best_log_score = -DBL_MAX;
    int move_id;
    int n_best_tree=0;
    const int report_every = std::max(1, nb_steps / 100);
    for (int step=0;step<nb_steps;step++){
        if (step % report_every == 0) write_progress(use_CNA ? 2 : 1, step, nb_steps, false);
        if (parameters.verbose) Rcpp::Rcout<<"MCMC step " <<step<<"  ----------------------------------------"<<std::endl;

        int max_move_index=4;
        if (step>=burn_in) max_move_index=7;
        if (step>burn_in && use_CNA) max_move_index = move_weights.size();

        move_id = select_move(max_move_index);
        switch(move_id){
            case 0:
                if (parameters.verbose) Rcpp::Rcout<<"Selected prune and reattach"<<std::endl;
                t_prime.prune_reattach();
                break;
            case 1:
                if (parameters.verbose) Rcpp::Rcout<<"Selected swap node labels"<<std::endl;
                t_prime.swap_node_labels();
                break;
            case 2:
                if (parameters.verbose) Rcpp::Rcout<<"Selected move SNV"<<std::endl;
                t_prime.move_SNV();
                break;
            case 3:
                if (parameters.verbose) Rcpp::Rcout<<"Selected split/merge node"<<std::endl;
                t_prime.split_merge_node();
                break;
            case 4:
                if (parameters.verbose) Rcpp::Rcout<<"Selected add/remove CNA"<<std::endl;
                t_prime.add_remove_CNA(use_CNA);
                break;
            case 5:
                if (parameters.verbose) Rcpp::Rcout<<"Selected move CNA"<<std::endl;
                t_prime.move_CNA();
                break;
            case 6:
                if (parameters.verbose) Rcpp::Rcout<<"Selected merge or duplicate CNA"<<std::endl;
                t_prime.merge_or_duplicate_CNA();
                break;
            case 7:
                if (parameters.verbose) Rcpp::Rcout<<"Selected exchange Loss/CNLOH"<<std::endl;
                t_prime.exchange_Loss_CNLOH();
                break;
            case 8:
                if (parameters.verbose) Rcpp::Rcout<<"Selected change alleles affected by CNA"<<std::endl;
                t_prime.change_alleles_CNA();
                break;
        }
        double acceptance_ratio = 0.0;
        if (t_prime.hastings_ratio>0.0){
            t_prime.compute_likelihood(allow_diff_dropoutrates && step>burn_in);
            t_prime.compute_prior_score();
            t_prime.update_full_score();
            double temperature = max_temperature - (max_temperature-1.0) * step / nb_steps;
            acceptance_ratio = std::exp((t_prime.log_score - t.log_score)/temperature + std::log(t_prime.hastings_ratio) /10.0);
        }
        
        double rd = ( (double)scigma_int31() ) /2147483647.0;
        if (parameters.verbose)  Rcpp::Rcout<<"t_prime score: " <<t_prime.log_score<<", t score: " << t.log_score
        <<", hastings ratio:"<<t_prime.hastings_ratio<< ", acceptance ratio:" << acceptance_ratio<< ",priorT "<<t.log_prior_score<<", priorT' "<<t_prime.log_prior_score<<std::endl;
        
        if (rd<=acceptance_ratio){
            // accept t_prime
            if (parameters.verbose) Rcpp::Rcout<<"Accepted move" <<std::endl;
            t = t_prime; 
        }
        else{
            // reject t_prime
            if (parameters.verbose) Rcpp::Rcout<<"Rejected move" <<std::endl;
            t_prime = t;
        }
        
        // compare score with best score
        if (t.log_score>best_log_score){
            best_log_score = t.log_score;
            best_tree = t;
            n_best_tree++;
        }
        if (parameters.verbose) Rcpp::Rcout<<"Current best score " <<best_log_score<<std::endl;

    }
}


int Inference::select_move(int max_move_index){
    // Sample a MCMC move, taking into account the weight of each move.
    double sum_weights=0;
    for (int i=0;i<max_move_index;i++) sum_weights+=move_weights[i];
    double rd = sum_weights * ( (double)scigma_int31() ) /2147483647.0;
    double cumulative_weight = 0;

    for (int i=0;i<max_move_index;i++){
        cumulative_weight+= move_weights[i];
        if (rd<=cumulative_weight){
            return i;
        }
    }
    return max_move_index;
}