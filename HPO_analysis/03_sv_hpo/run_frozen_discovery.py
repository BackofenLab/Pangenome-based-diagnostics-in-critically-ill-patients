                      
"""Compatibility entry point for v3.0.

The old frozen group/node workflow has been retired. This alias runs the new
precomputed-HPO-cluster, no-node pipeline.
"""
from run_hpo_precomputed_sv import main

if __name__ == "__main__":
    main()
