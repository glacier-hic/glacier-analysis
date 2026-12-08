"""Conventions shared by the R_AA analyses (AuAu-RHIC, PbPb-LHC) and the O+O analysis."""

#: jet constituents and charged tracks: p_T above this (GeV)
CONST_PTMIN = 0.2
#: |pid| of the particles a detector does not see (neutrinos): left out of full jets
INVISIBLE = (12, 14, 16)
#: a bin whose windows left out by the stitching rule carry more than this share of a
#: sample's yield is flagged
DROP_FLAG = 0.02
