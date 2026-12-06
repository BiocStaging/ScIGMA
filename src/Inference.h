// Copied from COMPASS (https://github.com/cbg-ethz/COMPASS, commit 8238988,
// GPL-3), Sollier et al. 2023, doi:10.1038/s41467-023-40378-8.
// Modified for ScIGMA, 2026: see inst/COPYRIGHTS.

#ifndef DEF_INFERENCE
#define DEF_INFERENCE

#include <vector>
#include <string>
#include "Tree.h"

class Inference{
    private:
        Scores* cache_scores;
        Tree t; // current tree
        Tree t_prime; // proposed tree
        Tree best_tree; // best tree seen so far
        bool allow_diff_dropoutrates;
        double max_temperature; // start MCMC at this temperature, and decreases to 1
        std::vector<double> move_weights;
        std::string tree_name;
        int index; // to identify the different chains that are run in parallel
        std::string progress_path; // file where this chain reports its progress ("" = no report)
        
    public:
        Inference(std::string name="best_tree.gv", double temperature=10.0,int index=-1);
        ~Inference();
        Tree find_best_tree(bool use_CNA=true,int nb_steps=5000, int burn_in=1000);
        void mcmc(bool use_CNA, int nb_steps, int burn_in=1000);
        int select_move(int max_move_index);

        // Progress report of the chain, read by the R session that started it:
        // one line "<phase> <step> <total>", or "done". It does not use the
        // random number generator, so the results do not depend on it.
        void set_progress(const std::string& path);
        void write_progress(int phase, int step, int total, bool done);

};

#endif