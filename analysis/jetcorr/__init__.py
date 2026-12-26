"""What the hadron-correlation analyses share (zjet/, dijet/): nothing here knows the trigger.

    runs       the analyses' data and figures: runs/<run>/{data,figures} (git-ignored)
    keys       angles and the portable random choices (event_key, key_index, key_uniform)
    weights    event weights sigma_k / N_k (x N_coll), effective events
    jetmap     jets with FastJet: anti-k_T, rho A with StripRho or, as an option, constituent
               subtraction (CS) (FastJet imported by the caller)
    jetfile    the jet finding as a step of its own: every sample's jets (rho A, CS, fragments alone) in a file
    jetres     a detector's jet energy resolution on a jet file's jets (CMS's values)
    figdata    every figure's data as .npz and .root next to its PNG
    replot     a figure redrawn from its .npz

The C++ mirror is analysis_root/common (AnaCommon.h, JetMap.h: rho A only).

Scripts put analysis/ on sys.path and import ``from jetcorr import ...``.
"""
