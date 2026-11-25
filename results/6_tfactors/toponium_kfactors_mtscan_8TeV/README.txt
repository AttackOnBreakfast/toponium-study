TOPONIUM K-FACTORS vs TOP MASS, pp -> t tbar, 8 TeV
====================================================

Contents
  mt_<m_t>/<distributionname>.csv   the 3 distributions of the 8 TeV run card, bin edges identical to the card:
      ATLAS_TTBAR_8TEV_LJ_DIF_MTTBAR     m_ttbar    345..1600 (7 bins)
      ATLAS_TTBAR_8TEV_LJ_DIF_PTT        pT_top     0..500 (8 bins)
      CMS_TTBAR_8TEV_2L_DIF_PTT-YT       2D |y_top| (0, 0.35, 0.85, 1.45, 2.5) x pT_top (0, 80, 150, 250, 600 GeV),
                                         16 cells, |y_top| slowest
  mt_<m_t>/other_binnings/          the two axes of the CMS 2D binning as 1D distributions (cms_2l_yt = abs_y_top_0-2.5,
                                    cms_2l_pTt = pT_top_0-600): the card's components of the 2D, not separate
                                    measurements
  m_t = 170, 171.25, 172.5, 173.75, 175 GeV
  K_vs_mt_summary.txt               K (+- MC error) for every bin with an effect, one column per mass (old names:
                                    m_ttbar_345-1600 = ATLAS_..._MTTBAR, pT_top_0-500 = ATLAS_..._PTT,
                                    abs_y_top_x_pT_top = CMS_..._PTT-YT)

How to use
  sigma_bin(with toponium) = K x sigma_bin(SM), bin by bin, at the m_t used for the SM prediction.
  K_norm = K / K(whole binning): use it for distributions normalised to their own integral.
  Above the threshold region K = 1 exactly (m_ttbar bins >= 400 GeV, pT_top >= 100 GeV, 2D cells with pT_top >= 80 GeV).

CSV columns
  <obs>_lo, <obs>_hi   bin edges (lower included, upper excluded); 2D binning: |y_t| edges, then pT_t edges
  K                    1 + Delta/C (see below)
  stat_err             Monte Carlo error on K
  model_unc            |K(p* < 100 GeV) - K(p* < 50 GeV)|: sensitivity to how far in p* the non-relativistic
                       Green's function is trusted. A convention-based spread, not a 1-sigma uncertainty.
  K_norm               K / K over the whole binning

Set-up (identical at every mass apart from m_t, Gamma_t; identical to the 13 TeV package apart from the beam energy)
  Process     p p -> t tbar -> (b l+ nu)(b~ l- nu~), l = e, mu, at sqrt(s) = 8 TeV (4 TeV beams); LO MadGraph5_aMC@NLO
              2.9.27; PDF CT25NNLO (its alpha_s). Tops reconstructed from their decay products (off-shell, parton level).
  Width       Gamma_t from the LO formula, normalised to 1.49 GeV at m_t = 173:
              170: 1.4011, 171.25: 1.4378, 172.5: 1.4750, 173.75: 1.5127, 175: 1.5509 GeV.
  Threshold   |M|^2 modified near threshold with Green's functions (Fuks et al., arXiv:2411.18962):
                gg:    |M_1|^2 |G1/G0|^2 + |M_8|^2 |G8/G0|^2   (colour singlet / octet parts)
                qqbar: |M|^2 |G8/G0|^2                         (pure octet at LO)
              in the region 2 m_t - 20 <= W <= 2 m_t + 4 GeV (W = m_ttbar) and p* < 80 GeV (p* = top momentum in the
              ttbar rest frame); |M|^2 unchanged elsewhere. G1/G0 and G8/G0 depend on m_t, Gamma_t and alpha_s only,
              not on sqrt(s): the tables are the same files as at 13 TeV.
  Singlet     JKT potential (Jezabek, Kuhn, Teubner, Z. Phys. C 56 (1992) 653) with its own two-loop alpha_s,
              alpha_s(mZ) = 0.12, NLO bracket, JKT infrared form below 5 GeV.
  Octet       repulsive Coulomb, alpha_s fixed at CT25NNLO's alpha_s(25 GeV) = 0.1469.
  K           C = SM cross section in the bin from a full-phase-space LO sample (10M events per mass);
              Delta = (topo - SM) in gg + (topo - SM) in qqbar, from dedicated threshold-window samples
              (1M events each), counted in 2 m_t - 20 <= W <= 2 m_t + 4 and p* < 100 GeV.

Limitations (please read before using)
  1. LO throughout; K is a ratio of LO predictions.
  2. Extent of the threshold region (the "window").
     |M|^2 is modified only for 2 m_t - 20 <= W <= 2 m_t + 4 GeV (W = m_ttbar), i.e. from 20 GeV below to 4 GeV
     above threshold, and p* < 80 GeV: the convention of Fuks et al. (W <= 350 GeV at m_t = 173). Outside it,
     plain LO SM. The window moves with m_t, so every mass gets the same slice around its own threshold.
     For the run-card distributions:
       - ATLAS m_ttbar 345-1600 (READ THIS): its first edge, 345 GeV, lies INSIDE the window (320-344 GeV at
         m_t = 170 up to 330-354 GeV at 175). The binning sees only the part of the window above 345 GeV, i.e. this
         fraction of the total Delta:
             m_t = 170: 0%   171.25: 11%   172.5: 33%   173.75: 65%   175: 89%
         So the first bin's K (1.0000 at m_t = 170 up to 1.0391 at 175) mainly tracks how much of the window lies
         above 345 GeV, not a physical m_t dependence of the toponium effect. At m_t = 170 the window ends at 344 GeV
         and K = 1 exactly by construction; a wider window would give that bin some above-threshold Coulomb
         enhancement. This is the distribution most sensitive to the matching choice below; all bins >= 400 GeV
         have K = 1 exactly. (The 13 TeV package has the same binning under other_binnings/, with the same caveat.)
       - pT_top and the 2D |y_top| x pT_top: contain the whole window (pT_top 0-500: 100% of Delta; the 2D:
         99.8%, the rest at |y_top| > 2.5), so their K is complete as defined and not affected by where the window
         edges fall. K varies smoothly, by < 0.001 between 170 and 175 GeV.
     What the window leaves out: the Coulomb enhancement above E = +4 GeV (it falls off slowly; at m_t = 173 the
     last 2 GeV below the edge still carry ~15% of Delta). Extending the window is NOT obviously better: far above
     threshold the fixed-order SM prediction (NLO/NNLO) already contains the leading Coulomb terms, so modifying
     |M|^2 there risks double counting when K multiplies a higher-order SM prediction. The cut at +4 GeV keeps the
     correction to the region where resummation is needed (bound states, threshold), at the price of possibly
     missing some of the above-threshold effect. This is a matching choice, not a numerical error.
  3. The singlet strength depends on the alpha_s normalisation: with alpha_s(mZ) = 0.12 (JKT) instead of 0.118,
     |G1/G0|^2 is 3-14% larger below threshold; K - 1 in the threshold bins is about 4% larger than with 0.118.
  4. model_unc covers only the p* variation; the items above are not included in it.

Numbers at a glance (K, MC error ~0.0001)
  bin                                   m_t = 170   171.25   172.5   173.75   175
  ATLAS m_ttbar 345-400 (see 2.)           1.0000   1.0040   1.0131   1.0270   1.0391
  ATLAS pT_top 0-60                        1.0396   1.0397   1.0399   1.0400   1.0402
  ATLAS pT_top 60-100                      1.0003   1.0003   1.0003   1.0003   1.0003
  CMS 2D |y_top| 0-0.35,    pT_top 0-80    1.0301   1.0302   1.0302   1.0305   1.0306
  CMS 2D |y_top| 0.35-0.85, pT_top 0-80    1.0285   1.0289   1.0290   1.0290   1.0294
  CMS 2D |y_top| 0.85-1.45, pT_top 0-80    1.0252   1.0251   1.0255   1.0254   1.0252
  CMS 2D |y_top| 1.45-2.5,  pT_top 0-80    1.0164   1.0161   1.0162   1.0160   1.0161
  inclusive (all bins)                     1.0094   1.0093   1.0093   1.0092   1.0091

Compared with 13 TeV (same set-up, same G tables)
  The toponium effect per channel inside the window is the same at both energies (at m_t = 172.5: gg topo/SM = 2.515
  vs 2.516, qqbar 0.779 vs 0.778); what changes is the mix. qqbar is 32% of the window cross section at 8 TeV
  (24% at 13 TeV) and the threshold region is a larger part of the total, so the inclusive K is slightly higher
  (1.0093 vs 1.0087). Per bin: pT_top and m_ttbar K are 0.0003-0.004 lower at 8 TeV (more of the repulsive octet);
  the effect is more central in rapidity (2D, |y_top| 0-0.35: 1.0302 vs 1.0293; 1.45-2.5: 1.0162 vs 1.0211).

Production (MSU HPCC, 2026-11-17): 70 MadGraph jobs (14 per mass), 70M events, scavenger QOS (preempted jobs
  requeued and rerun from scratch).

Checks done on this run
  m_t = 170 in full on the cluster: beam energy (ebeam1 = ebeam2 = 4000 GeV in all 5 outputs), param_card m_t/Gamma_t,
  matrix-element threshold E = W - 2 m_t and window, generation window (W <= 2 m_t + 4), dummy_cuts window.
  Every mass: G tables copied from the 13 TeV run at the same m_t, Gamma_t (identical to < 1e-9), 14 samples
  (10x1M SM full phase space + 4x1M window; one window sample at 171.25 has 986k events, normalised by its own count),
  max W of window samples = 2 m_t + 4, qqbar beam-mirror symmetry (<y_ttbar> = 0 within errors), identical CSV
  layout (5 binnings, 39 bins) at every mass. Cross section: sigma(8 TeV)/sigma(13 TeV) of the SM samples = 0.307 at
  m_t = 170 (6.700 vs 21.825 pb), as expected for LO t tbar.
