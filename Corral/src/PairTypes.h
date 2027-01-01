//---------------------------------------------------------------
//
//	PairTypes:	specifies 2 particles to calculate R2 for... 
//			PairTypes[0][...] is ParticleID for particle 1 in this pair
//			PairTypes[1][...] is ParticleID for particle 2 in this pair
//			PairTypes[2][...] is N_min for this pair (README_Finalize step 3, option A, user 2026-09-26):
//				a zvtx bin counts in the Zvtx average of a (dy,dphi) bin only if N_exp = nevt*rho2(M) >= N_min
//				there (evaluated at full statistics in Finalize). 0 = the old rule (rho2(M)>0).
//				(Legacy STAR use of this field, now free: kCentralityStyle =2 refmult2, =3 refmult3.)
//				2026-09-26 values: pions and V0-pi 10 (signed off); V0-V0 1 (too sparse for 10 with the
//				current production: N_min>=5 leaves no valid bin) -- revisit with the bigger dataset.
//			PairTypes[3][...] is the y bin width in units of 0.01 (2026-10-05, user; 5 = 0.05): y1, y2 and dy all use it.
//				Each species window (abs(y) < Species_yu, fluct_common.h: full widths pi 2.0, K, p 1.0,
//				K0s/Lambda/Lbar 1.4) must hold a whole number of bins, so only the values listed after "bw allowed"
//				on each row are valid (common divisors of the two windows, >= 2 bins;
//				finer values are there for when the datasets grow); corral stops
//				at startup on any other value. Starting values from the ana573_v5 canary (empty mixed bins);
//				2026-10-06 retune from the first 46-pairtype ana573 canary: K-K, K-p coarser; p-pbar, pbar-pbar 0.08;
//				pi-pi, pi-K, pi-p 0.04, pi-V0 0.05, K-Lambda, K-K0s 0.20 on trial (back off if the next canary shows empty bins).
//
//			PairTypes[4][...] is the dE/dx gate used for the pi, K, p legs of this pair (2026-12-24, user):
//				0 = exclusive (the PID of the singles: pi, then p outside K, then K outside p, below the ptot caps Species_pmax_pid);
//				1 = the whole band, as KFP: inside the leg's own gate, 0.1 < p < 5 GeV/c, whatever other gate it is also in.
//				It changes only this row (its singles, R2, C(Q), Minv). Everything else stays exclusive. Only opposite-charge pairs
//				of pi, K, p: in a same-charge pair one track could be both legs (corral stops at startup).
//---------------------------------------------------------------
//
// ---- 2026-09-28 (README_PID.md): 28 pair types, rearranged by the user: pions 0-3 (unchanged -- code writing
// ---- pion-only histograms assumes ipaty<=3), then K+K-, p-pbar, p-p, pbar-pbar, p-pi, p-V0, pi-V0, V0-V0.
// ---- pi-V0 now has the pion FIRST (was V0 first): dphi = phi(pi)-phi(V0), the opposite sign of pre-2026-09-28 outputs.
// ---- N_min: pion-containing 10 (pi-K too, 2026-10-05); the sparser K-K, p-p, p-V0, V0-V0 types 1 for now.
// ---- 2026-10-05 (user): 46 pair types: + K+K+, K-K-, pi-K, K-p, K-V0, K-K0s, p-K0s. pi-p now has the pion FIRST
// ---- (was p first): dphi = phi(pi)-phi(p), the opposite sign of pre-2026-10-05 outputs.
// ---- 2026-10-11 (user): 49 pair types: + h+h-, h+h+, h-h- (h = every accepted charged track, dE/dx PID ignored;
// ---- pion pT cut and bin width, in eta: abs(eta) < 1.1, Hadron_etau in fluct_common.h).
// ---- 2026-12-23 (user): 60 pair types: + deuterons (pi-d, K-d, p-d, d-d; the lighter species first). d, dbar: seed pT/A > 0.5 GeV/c,
// ---- pT > 1.0 GeV/c, abs(y) < 0.6 (README_PID.md sec 13). Bin widths and N_min are first values, sparse: retune on the first full sample.
// ---- 2026-12-24 (user): the 11 deuteron pairs are commented out, 49 pair types again (60 need 7.2 GB per chunk, 49 need 6.3 GB; the jobs
// ---- request 8G). First study how clean d, dbar are with DCA and seed / full-track momentum cuts (README_SpallationCuts.md). The d, t PID and its QA stay on.
// ---- 2026-12-24, later (user): the deuteron pairs are back on, + K+dbar, K-dbar, p-dbar, pbar-dbar: 64 pair types.
// ---- + 3 whole-band test rows (K+K-, K+pbar, K-p): 67.
// ---- Jobs request 12G (run_m_array.bash; 67 pair types use 8.2 GB).
// ---- 2026-12-25 (user): d, dbar: seed pT/A > 0.35, seed p < 1.0 GeV/c, abs(y) < 0.4, + quality, DCA and seed-match cuts (README_PID.md sec 13); pi-d bw 10 -> 20.
// ---- 2026-12-30 (user), from the mixed pairs per bin of a 772-chunk TightDCA test scaled to the full ana591pp sample (no new empty mixed bins with
// ---- N_min 10): K-K 10 -> 7, p-pbar and pbar-pbar 8 -> 6, K-Lambda types 20 -> 14, K-K0s and p-K0s 20 -> 5, K0s-K0s 35 -> 14, K0s-Lambda types
// ---- 35 -> 20. N_min 1 -> 10 except Lambda-Lambda types and deuteron pairs (too rare).
// ---- 2027-01-01 (user): y windows of K and p 0.5 (were 0.7, 0.6; fluct_common.h): K-K 7 -> 5, p-p types 6 -> 5, K-Lambda types 14 -> 10 to fit them.
static const int NPairTypes		= 67;
static const int PairTypes_Info[NPairTypes][5]= {
	{ kParticleIDPionPlus,     kParticleIDPionMinus   ,10,   4, 0 },	// 0  pi+ pi-                  bw: 1 2 4 5 8 10 20 25 40 50 100
	{ kParticleIDPionMinus,    kParticleIDPionPlus    ,10,   4, 0 },	// 1  pi- pi+  	               bw: 1 2 4 5 8 10 20 25 40 50 100
	{ kParticleIDPionPlus,     kParticleIDPionPlus    ,10,   4, 0 },	// 2  pi+ pi+                  bw: 1 2 4 5 8 10 20 25 40 50 100
	{ kParticleIDPionMinus,    kParticleIDPionMinus   ,10,   4, 0 },	// 3  pi- pi-                  bw: 1 2 4 5 8 10 20 25 40 50 100
	{ kParticleIDKaonPlus,     kParticleIDKaonMinus   ,10,   5, 0 },	// 4  K+ K- (phi)              bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonPlus,     kParticleIDKaonPlus    ,10,   5, 0 },	// 5  K+ K+                    bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonMinus,    kParticleIDKaonMinus   ,10,   5, 0 },	// 6  K- K-                    bw: 1 2 4 5 10 20 25 50
	{ kParticleIDProton,       kParticleIDAntiProton  ,10,   5, 0 },	// 7  p pbar                   bw: 1 2 4 5 10 20 25 50
	{ kParticleIDProton,       kParticleIDProton      ,10,   5, 0 },	// 8  p p                      bw: 1 2 4 5 10 20 25 50
	{ kParticleIDAntiProton,   kParticleIDAntiProton  ,10,   5, 0 },	// 9  pbar pbar                bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionPlus,     kParticleIDKaonMinus   ,10,   4, 0 },	// 10 pi+ K-                   bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionMinus,    kParticleIDKaonPlus    ,10,   4, 0 },	// 11 pi- K+                   bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionPlus,     kParticleIDKaonPlus    ,10,   4, 0 },	// 12 pi+ K+                   bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionMinus,    kParticleIDKaonMinus   ,10,   4, 0 },	// 13 pi- K-                   bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionPlus,     kParticleIDAntiProton  ,10,   4, 0 },	// 14 pi+ pbar                 bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionMinus,    kParticleIDProton      ,10,   4, 0 },	// 15 pi- p (Lambda, Delta0)   bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionPlus,     kParticleIDProton      ,10,   4, 0 },	// 16 pi+ p (Delta++)          bw: 1 2 4 5 10 20 25 50
	{ kParticleIDPionMinus,    kParticleIDAntiProton  ,10,   4, 0 },	// 17 pi- pbar                 bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonPlus,     kParticleIDAntiProton  ,10,  10, 0 },	// 18 K+ pbar                  bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonMinus,    kParticleIDProton      ,10,  10, 0 },	// 19 K- p                     bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonPlus,     kParticleIDProton      ,10,  10, 0 },	// 20 K+ p                     bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonMinus,    kParticleIDAntiProton  ,10,  10, 0 },	// 21 K- pbar                  bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonPlus,     kParticleIDLambda      ,10,  10, 0 },	// 22 K+ Lambda                bw: 1 2 4 5 10 20
	{ kParticleIDKaonPlus,     kParticleIDAntiLambda  ,10,  10, 0 },	// 23 K+ Lbar                  bw: 1 2 4 5 10 20
	{ kParticleIDKaonMinus,    kParticleIDLambda      ,10,  10, 0 },	// 24 K- Lambda                bw: 1 2 4 5 10 20
	{ kParticleIDKaonMinus,    kParticleIDAntiLambda  ,10,  10, 0 },	// 25 K- Lbar                  bw: 1 2 4 5 10 20
	{ kParticleIDProton,       kParticleIDLambda      ,10,  20, 0 },	// 26 p Lambda                 bw: 1 2 4 5 10 20
	{ kParticleIDProton,       kParticleIDAntiLambda  ,10,  20, 0 },	// 27 p Lbar                   bw: 1 2 4 5 10 20
	{ kParticleIDAntiProton,   kParticleIDLambda      ,10,  20, 0 },	// 28 pbar Lambda              bw: 1 2 4 5 10 20
	{ kParticleIDAntiProton,   kParticleIDAntiLambda  ,10,  20, 0 },	// 29 pbar Lbar                bw: 1 2 4 5 10 20
	{ kParticleIDPionPlus,     kParticleIDKshort      ,10,   5, 0 },	// 30 pi+ K0s (K*+)            bw: 1 2 4 5 10 20
	{ kParticleIDPionMinus,    kParticleIDKshort      ,10,   5, 0 },	// 31 pi- K0s (K*-)            bw: 1 2 4 5 10 20
	{ kParticleIDPionPlus,     kParticleIDLambda      ,10,   5, 0 },	// 32 pi+ Lambda (Sigma*+)     bw: 1 2 4 5 10 20
	{ kParticleIDPionMinus,    kParticleIDLambda      ,10,   5, 0 },	// 33 pi- Lambda (Sigma*-,Xi-) bw: 1 2 4 5 10 20
	{ kParticleIDPionPlus,     kParticleIDAntiLambda  ,10,   5, 0 },	// 34 pi+ Lbar                 bw: 1 2 4 5 10 20
	{ kParticleIDPionMinus,    kParticleIDAntiLambda  ,10,   5, 0 },	// 35 pi- Lbar                 bw: 1 2 4 5 10 20
	{ kParticleIDKaonPlus,     kParticleIDKshort      ,10,   5, 0 },	// 36 K+ K0s                   bw: 1 2 4 5 10 20
	{ kParticleIDKaonMinus,    kParticleIDKshort      ,10,   5, 0 },	// 37 K- K0s                   bw: 1 2 4 5 10 20
	{ kParticleIDProton,       kParticleIDKshort      ,10,   5, 0 },	// 38 p K0s                    bw: 1 2 4 5 10 20
	{ kParticleIDAntiProton,   kParticleIDKshort      ,10,   5, 0 },	// 39 pbar K0s                 bw: 1 2 4 5 10 20
	{ kParticleIDKshort,       kParticleIDKshort      ,10,  14, 0 },	// 40 K0s K0s                  bw: 1 2 4 5 7 10 14 20 28 35 70
	{ kParticleIDLambda,       kParticleIDLambda      , 1,  35, 0 },	// 41 Lambda Lambda            bw: 1 2 4 5 7 10 14 20 28 35 70
	{ kParticleIDAntiLambda,   kParticleIDAntiLambda  , 1,  35, 0 },	// 42 Lbar Lbar                bw: 1 2 4 5 7 10 14 20 28 35 70
	{ kParticleIDKshort,       kParticleIDLambda      ,10,  20, 0 },	// 43 K0s Lambda               bw: 1 2 4 5 7 10 14 20 28 35 70
	{ kParticleIDKshort,       kParticleIDAntiLambda  ,10,  20, 0 },	// 44 K0s Lbar                 bw: 1 2 4 5 7 10 14 20 28 35 70
	{ kParticleIDLambda,       kParticleIDAntiLambda  , 1,  35, 0 },	// 45 Lambda Lbar              bw: 1 2 4 5 7 10 14 20 28 35 70
	{ kParticleIDhPlus,        kParticleIDhMinus      ,10,   4, 0 },	// 46 h+ h-   (abs(eta) < 1.1)  bw: 1 2 4 5 10 11 20 22 44 55 110
	{ kParticleIDhPlus,        kParticleIDhPlus       ,10,   4, 0 },	// 47 h+ h+   (abs(eta) < 1.1)  bw: 1 2 4 5 10 11 20 22 44 55 110
	{ kParticleIDhMinus,       kParticleIDhMinus      ,10,   4, 0 },	// 48 h- h-   (abs(eta) < 1.1)  bw: 1 2 4 5 10 11 20 22 44 55 110
//---- light-nucleus pairs, in the order of the pi-p, K-p rows (opposite charge first, conjugates side by side).
//---- d and dbar are never merged: spallation from the beam pipe makes d, not dbar.
	{ kParticleIDPionPlus,     kParticleIDAntiDeuteron, 1,  20, 0 },	// 49 pi+ dbar                   bw: 1 2 4 5 8 10 20 40
	{ kParticleIDPionMinus,    kParticleIDDeuteron    , 1,  20, 0 },	// 50 pi- d                      bw: 1 2 4 5 8 10 20 40
	{ kParticleIDPionPlus,     kParticleIDDeuteron    , 1,  20, 0 },	// 51 pi+ d                      bw: 1 2 4 5 8 10 20 40
	{ kParticleIDPionMinus,    kParticleIDAntiDeuteron, 1,  20, 0 },	// 52 pi- dbar                   bw: 1 2 4 5 8 10 20 40
	{ kParticleIDKaonPlus,     kParticleIDAntiDeuteron, 1,  20, 0 },	// 53 K+ dbar (L(1520))          bw: 1 2 4 5 10 20
	{ kParticleIDKaonMinus,    kParticleIDDeuteron    , 1,  20, 0 },	// 54 K- d (L(1520))             bw: 1 2 4 5 10 20
	{ kParticleIDKaonPlus,     kParticleIDDeuteron    , 1,  20, 0 },	// 55 K+ d                       bw: 1 2 4 5 10 20
	{ kParticleIDKaonMinus,    kParticleIDAntiDeuteron, 1,  20, 0 },	// 56 K- dbar                    bw: 1 2 4 5 10 20
	{ kParticleIDProton,       kParticleIDAntiDeuteron, 1,  20, 0 },	// 57 p dbar                     bw: 1 2 4 5 10 20
	{ kParticleIDAntiProton,   kParticleIDDeuteron    , 1,  20, 0 },	// 58 pbar d                     bw: 1 2 4 5 10 20
	{ kParticleIDProton,       kParticleIDDeuteron    , 1,  20, 0 },	// 59 p d                        bw: 1 2 4 5 10 20
	{ kParticleIDAntiProton,   kParticleIDAntiDeuteron, 1,  20, 0 },	// 60 pbar dbar                  bw: 1 2 4 5 10 20
	{ kParticleIDDeuteron,     kParticleIDAntiDeuteron, 1,  40, 0 },	// 61 d dbar                     bw: 1 2 4 5 8 10 16 20 40
	{ kParticleIDDeuteron,     kParticleIDDeuteron    , 1,  40, 0 },	// 62 d d                        bw: 1 2 4 5 8 10 16 20 40
	{ kParticleIDAntiDeuteron, kParticleIDAntiDeuteron, 1,  40, 0 },	// 63 dbar dbar                  bw: 1 2 4 5 8 10 16 20 40
//---- whole-band test rows (5th field = 1), to compare with rows 4, 18, 19. Keep band rows after all exclusive rows: Finalize takes a species' singles from its first row.
	{ kParticleIDKaonPlus,     kParticleIDKaonMinus   ,10,  10, 1 },	// 64 K+ K- [band]               bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonPlus,     kParticleIDAntiProton  ,10,  10, 1 },	// 65 K+ pbar [band]             bw: 1 2 4 5 10 20 25 50
	{ kParticleIDKaonMinus,    kParticleIDProton      ,10,  10, 1 } 	// 66 K- p [band]                bw: 1 2 4 5 10 20 25 50
};

//---- end of PairTypes.h

