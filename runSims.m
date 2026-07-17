% runSims.m
% Top-level entry point: full simulation matrix used in the paper.
%
% Every run persists per-(setup, SE) results under
%   Results_k<K>_l<L>_Wmax<W>[_greedy|_noFH|_greedyPrune]/
% and can be interrupted/resumed at any time (existing .mat files are
% skipped). After all runs complete, execute plotPaperResults to
% regenerate the paper figures into Figs/.
%
% Signature reminders:
%   runULCellFreeSINRaware(RUDURatio, nbUEs, Wmax [, nbSetups, nbRealizations])
%     - RUDURatio = 4 -> L = 16 O-RUs; = 9 -> L = 36; = 12 -> L = 48
%     - proposed = greedy anchor + ILP/directed-cuts + energy-descent prune
%   runBaselines(RUDURatio, nbUEs, Wmax, mode [, nbSetups, nbRealizations])
%     - mode = 'greedy' | 'noFH' | 'greedyPrune'
%
% For a quick sanity run, pass small Monte-Carlo dimensions, e.g.
%   runULCellFreeSINRaware(9, 16, 7, 10, 10);
%
% Run blocks are independent (no shared state); comment blocks in/out freely.

clear;

%% ---------------------------------------------------------------------
%% Block 1 - Main configurations (transport-aware)
%% L = 16 (RUDURatio = 4) and L = 36 (RUDURatio = 9), K in {4,8,12,16}
%% ---------------------------------------------------------------------
runULCellFreeSINRaware(4, 4,  7); clear;
runULCellFreeSINRaware(4, 8,  7); clear;
runULCellFreeSINRaware(4, 12, 7); clear;
runULCellFreeSINRaware(4, 16, 7); clear;

runULCellFreeSINRaware(9, 4,  7); clear;
runULCellFreeSINRaware(9, 8,  7); clear;
runULCellFreeSINRaware(9, 12, 7); clear;
runULCellFreeSINRaware(9, 16, 7); clear;

%% ---------------------------------------------------------------------
%% Block 2 - Fronthaul-cap (Wmax) sweep, densified + heavy load (L=36, K=16)
%% (Wmax = 7 is already covered by Block 1)
%% ---------------------------------------------------------------------
runULCellFreeSINRaware(9, 16, 2); clear;
runULCellFreeSINRaware(9, 16, 3); clear;
runULCellFreeSINRaware(9, 16, 4); clear;
runULCellFreeSINRaware(9, 16, 5); clear;
runULCellFreeSINRaware(9, 16, 6); clear;
runULCellFreeSINRaware(9, 16, 8); clear;
runULCellFreeSINRaware(9, 16, 9); clear;

%% ---------------------------------------------------------------------
%% Block 3 - Baselines, compared where the per-DU cap actually binds:
%%   densified + heavy load (L=36, K=16) at Wmax = 7 and the tighter
%%   Wmax = 5. Two baselines are plotted: greedyPrune (the strong
%%   greedy-family representative, isolating the prune's energy
%%   contribution from the ILP/cuts) and noFH (radio-centric, cap-agnostic).
%%   The plain 'greedy' mode is no longer plotted (it overlaps noFH at these
%%   caps); the runs are kept commented for reference/reproducibility.
%%   The proposed scheme at these points is already produced by Blocks 1-2.
%% ---------------------------------------------------------------------
% runBaselines(9, 16, 7, 'greedy');    clear;   % overlaps Radio-Centric; not plotted
runBaselines(9, 16, 7, 'noFH');        clear;
runBaselines(9, 16, 7, 'greedyPrune'); clear;
% runBaselines(9, 16, 5, 'greedy');    clear;   % overlaps Radio-Centric; not plotted
runBaselines(9, 16, 5, 'noFH');        clear;
runBaselines(9, 16, 5, 'greedyPrune'); clear;

%% ---------------------------------------------------------------------
%% Block 4 - Exploration: keep the cap "castrating" (ceiling < L, reached
%%   by the non-aware schemes at high SE) while giving the proposed scheme
%%   room to save energy below the ceiling at SE = 8-10. Pick the final
%%   paper config from these results (decision rule in the plan).
%%     Option A: L=36, Wmax=8   (ceiling 32 < 36)
%%     Option B: L=48, Wmax=7   (ceiling 28 << 48; denser -> smaller clusters)
%% ---------------------------------------------------------------------
% Option A
runULCellFreeSINRaware(9, 16, 8);       clear;   % also in Block 2
% runBaselines(9, 16, 8, 'greedy');     clear;   % overlaps Radio-Centric; not plotted
runBaselines(9, 16, 8, 'noFH');         clear;
runBaselines(9, 16, 8, 'greedyPrune');  clear;
% Option B
runULCellFreeSINRaware(12, 16, 7);      clear;
% runBaselines(12, 16, 7, 'greedy');    clear;   % overlaps Radio-Centric; not plotted
runBaselines(12, 16, 7, 'noFH');        clear;
runBaselines(12, 16, 7, 'greedyPrune'); clear;

%% ---------------------------------------------------------------------
%% Block 5 - Optimality-gap certification on a small instance
%%   (L=8, K=4, Wmax=1). Runs the proposed scheme on the instance, then
%%   certifies it against the exhaustive optimum (ascending-power search
%%   with early stop). Prints a paper-ready summary sentence.
%% ---------------------------------------------------------------------
runULCellFreeSINRaware(2, 4, 1, 20, 30); clear;
bruteForceGap(20, 30);

%% ---------------------------------------------------------------------
%% Aggregation / figures
%% ---------------------------------------------------------------------
plotPaperResults;
