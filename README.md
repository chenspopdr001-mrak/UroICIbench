# UroICIbench 0.2.3

Companion to the UroICIbench manuscript (`v2.7`). Version `0.2.3` updates `JAVELIN_Angio` in `S2` and all 14 bundled benchmark tables (`S1`–`S6C`) to the official 26-gene `S8_Renal101_Angio_signature` (`B9991003_rc3_Angiogenesis`, Motzer et al. *Nat Med* 2020) and adds the aggregate three-signature cross-trial replication & mismatch-decomposition archive in `signature_replication_v2/` (0/255 interactions meet global 5% FDR, min `q_global = 0.0591`; 19/153 single-arm random controls pass global 5% FDR). The original 0.1.0 analysis has different endpoint and random-control definitions.

~~~r
library(UroICIbench)
interactions <- benchmark_table("S4A")
controls <- benchmark_table("S3")
subset(interactions, signature == "IMmotion_Teff" & reference == "Targeted")
sum(controls$q_global < 0.05)
benchmark_table("S6A")
pool_trial_pfs()
~~~

Use the source PFS_STATUS string for IMmotion150. Loading a legacy harmonized file from the original data/harmonized directory reconciles its clinical records with the adjacent data/raw cBioPortal tables. Custom imports accept PFS_STATUS, OS_STATUS, or trial-specific numeric source fields. Codes outside the binary source dictionary raise an error.

For the three single-arm controls pass the full trial expression matrix and clinical table to eval_random_control, then select arm_value. Publication seeds are 210501 for IMmotion150 combination PFS, 210502 for JAVELIN101 combination PFS and 210504 for IMvigor210 monotherapy OS. Use os_time and os_event for OS. The scoring rule is the within-arm mean gene z-score for both observed and random sets. Use all 51 sets and 1000 draws to reproduce the fixed stream. Apply p.adjust(..., "BH") to all 153 empirical P values together for the global family. The function also returns the within-context adjustment.

Interaction models use normalized ssGSEA scores across the full trial and standardize the score within the two-arm contrast. The CheckMate randomized contrast uses CM-025 only. Apply BH to all 255 interaction P values for the global test family. The published tables retain both global and context-specific adjustments. plot_decision_matrix displays descriptive score associations and carries no regimen recommendation.

Study authors: Xin Liu, Kun Liu, Wei Liu, Qiang Chen. Package maintainer: Qiang Chen <ndyfy09658@ncu.edu.cn>.
