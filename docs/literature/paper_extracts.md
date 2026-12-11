# Paper extracts: evaluation and architecture

These are condensed notes on the 35 papers in `data_acquisition/PAPER_FULL_READ_STATUS.tsv`, the list used for dataset selection. They were written 2026-12-09 for the two toolboxes:

- [../toolbox_metrics.md](../toolbox_metrics.md)
- [../toolbox_architectures.md](../toolbox_architectures.md)

**Read status** for each paper is one of:

- **full**: the main text was read.
- **partial**: roughly the first 40k characters were read verbatim, and the rest came from a tool summary. Items from the summary are marked [S] in the raw reports.
- **secondary**: only a code README, a published highlight, a supplement or a peer-review file was read.

The raw extraction reports are in `data_acquisition/LITERATURE_RAW_EXTRACTS_2026-12-09.md`, which is gitignored.

**Comparing numbers across papers.** Nearly every paper defines "PCC" a little differently:

- per gene within a slide, or pooled over a held-out patient;
- averaged over all genes or over the top-k genes;
- mean or median.

Absolute numbers from different papers are therefore not comparable unless the protocol matches.

---

## Benchmarks and evaluation papers

### SpatialBench: Wang et al., Nat Commun 2025 (`natcomms2025spatialbench`). Partial.
- **Evaluation:**
  - 11 methods; "28 metrics" in 5 categories:
    - within-image prediction: PCC, MI, SSIM, JS-divergence, NRMSE, and AUC on binarised expression (>10 vs <10 counts, and non-zero vs zero);
    - generalisability: TCGA pseudobulk vs bulk RNA-seq;
    - clinical: C-index and log-rank;
    - usability: a score out of 31;
    - compute.
  - Aggregation: metric per image, then mean per patient, then mean per gene.
  - 4-fold CV with each patient's sections kept in the same fold; checkpoint chosen by best validation PCC.
  - Gene sets: HVG (scran top 10%), SVG (SPARK-X; top 20 shared across sections), HSG (sparse genes, zero fraction >0.6).
- **Results:**
  - Best on ST: EGNv2 (PCC 0.28, SSIM 0.22, AUC 0.65).
  - Best on Visium-Kidney: DeepPT, HVG/SVG PCC 0.45/0.47.
  - Average ST correlations stay below 0.25.
  - Pseudobulk vs TCGA bulk: 0.33–0.53.
  - Survival log-rank results are significant under resubstitution, but almost all lose significance under CV.
- **Architecture lessons:**
  - "The most complex deep-learning architectures involving more components were not superior."
  - Neighbour and global context did not help at ST/Visium spot spacing.
  - Exemplars helped.
  - DeepPT is sensitive to H&E quality (r = 0.53 with the QC principal component); stain normalisation reduces this.
- **Recommendations:** evaluate on HVG/SVG, not on all genes (averaging white-noise genes is meaningless). Report usability.

### Comprehensive assessment: Xie et al., Bioinf Adv 2026 (`bioinformatics2025spatialDL`). Partial.
- **Evaluation:**
  - Metrics: PCC, Spearman, cosine (judged "not very informative"), SSIM, and a Moran's I-based spatial correlation. All computed per gene across spots.
  - Splits: leave-one-sample-out, plus out-of-distribution tests across cancers (cSCC↔melanoma, cSCC→HER2ST), technical batches (Wu↔10x breast) and resolutions (HER2ST 100 µm ↔ Visium).
  - Ranking: Friedman/Nemenyi. BLEEP 1.66, DeepPT 2.25, STimage 2.62 (the top 3 are not significantly different), then DeepSpaCE, ST-Net, Hist2ST, HisToGene.
- **Findings:**
  - Target transform: log1p alone is best. Adding library-size normalisation, or combining it with log, hurts.
  - Foundation-model embeddings (Virchow2) "markedly improve" every method.
  - PCC rises with a gene's Moran's I and mean, and falls with its dropout rate.
  - Models trained at 100 µm resolution transfer worse to Visium than the reverse.
  - Transformers over all spots don't scale to thousands of spots.
- **Recommendations:** targeted gene sets; prioritise genes with high Moran's I and low dropout; uncertainty quantification; foundation models.

### Impact of data quality: Genome Biol 2026 (`pmc2025spatialquality`). Full.
- **Evaluation:** per-gene PCC on held-out patches, plus normalised rMSE (rMSE / range), averaged over 5 trained models.
- **Setup:** frozen ResNet50 (or UNI) features into a 4-layer MLP with MSE loss.
- **Data-quality comparisons (mean PCC):**
  - Same breast block: Xenium-derived pseudo-spots 0.715 vs Visium 0.519.
  - Xenium molecular data with a Visium image: 0.605.
  - UNI: 0.529 on Visium vs 0.734 on Xenium.
- **Degradation experiments:**
  - Adding Poisson noise or sparsity lowers PCC monotonically.
  - Imputation (KNN, MAGIC, scVI) raises test PCC but lowers PCC on an independent replicate section.
  - Rescanning the image barely matters (0.519 → 0.526).
- **Lesson:** label noise is the ceiling, so validate any denoising on independent data.

### HEST-1k / HEST-Benchmark: Jaume et al., NeurIPS D&B 2024 (`jaume2024hest1k`). Partial.
- **Benchmark design:**
  - 9 tasks (IDC, PRAD, PAAD, SKCM, COAD, READ, ccRCC, LUAD, LYMPH-IDC).
  - Genes: top 50 by normalised variance, after dropping genes detected in <10% of spots. Targets are log1p.
  - Patches: 224 px at 20x, i.e. 112 µm.
  - Model: frozen encoder, then PCA(256) + ridge (λ = 100/M), or XGBoost.
  - Patient-stratified k-fold CV with k = number of patients. Pearson correlation averaged over folds.
- **Average Pearson, PCA + ridge:**

  | Encoder | PCC |
  |---|---|
  | ResNet50-ImageNet | 0.326 |
  | CTransPath | 0.345 |
  | Phikon | 0.366 |
  | CONCH | 0.371 |
  | REMEDIS | 0.374 |
  | GigaPath | 0.385 |
  | UNI | 0.386 |
  | Virchow | 0.398 |
  | Virchow2 | 0.398 |
  | UNIv1.5 | 0.409 |
  | **H-Optimus-0** | **0.415** |

- **Scaling:** PCC rises with encoder parameter count on a log scale (R = 0.81) [S]; the link to pretraining-data size is weaker.

### HESCAPE: Gindra et al., 2025 (`gindra2025hescape`). Partial.
- **Retrieval benchmark:** Recall@k (image→gene and gene→image).
- **Expression prediction:** HEST protocol (top-50 HVG, frozen features + ridge, PCC/MSE, patient-level CV).
- **Findings:**
  - CLIP-style contrastive image–gene pretraining *degrades* direct expression prediction compared with the plain foundation-model encoder.
  - Batch effects (scib batch-silhouette) limit alignment.
  - The gene encoder drives retrieval quality.

---

## Spot-level regression: single patch

### ST-Net: He et al., Nat Biomed Eng 2020 (`he2020stnet`). Full (author PDF, local text extraction).
- **Data and model:**
  - 23 patients, 68 sections, 30,612 spots on legacy ST (100 µm spots).
  - 224 px patches (~150 µm).
  - DenseNet-121, ImageNet weights, *all layers fine-tuned*, 250 genes chosen by highest mean.
  - Targets: library-normalised with pseudocount 1, then log. Loss: MSE.
  - SGD, lr 1e-6, momentum 0.9, up to 50 epochs, batch 32. Epoch count chosen by an inner 4-fold CV.
  - Augmentation: random 90° rotations and flips. **Test-time augmentation:** predictions averaged over the 8 dihedral symmetries.
- **Evaluation:**
  - Leave-one-patient-out; PCC per gene across all spots of the held-out patient.
  - Headline: **102/250 genes correlate positively in ≥20 of 23 patients** (binomial, FDR 0.05). RMSE 0.31.
  - **Smoothed truth** (3×3 spot average) gives higher correlations; the authors take this to mean the model learns denoising.
  - **External 10x Visium:** 207/234 genes positive, mean r = 0.33; AUROC for high vs low expression 0.73.
  - **TCGA:** pseudobulk correlates positively with bulk for 177/249 genes (55 significant at FDR 0.05). IDC vs ILC subtype AUROC 0.83 from predicted pseudobulk vs 0.81 directly from images.
- **Baselines:**
  - **Pathologist tumour/normal label:** predict the other patients' mean expression in tumour or normal tissue. Only **35 genes** reach ≥20/23 patients, vs 102 for ST-Net.
  - Hand-crafted features and an NMF cell-type composition model are also compared.
  - Tumour-only analysis: 63 genes still predicted. Normal-only: 27 genes.
- **Ablations:** window size and magnification matter. Shared multi-output vs per-gene models perform about the same. ImageNet pretraining gives a substantial gain.

### HE2Gene: Chen et al., Bioinformatics 2024 (`bioinformatics2024he2gene`). Partial.
- **Model:** ResNet50 (ImageNet, fine-tuned), multi-task:
  - 250 target genes (MSE);
  - auxiliary regression on all ~19k non-target genes;
  - tumour/normal classification (BCE);
  - a spatial-consistency loss between 3×3 neighbours that share a pathologist label.
- **Metrics:** aPCC, aMSE, NGPC (number of genes with positive correlation).
- **Results (HBCIS):** baseline 0.135 → auxiliary genes 0.160 → full 0.182 aPCC.
  - Other methods: ST-Net 0.132, linear probe on ImageNet ResNet50 0.125, random forest 0.103, kNN 0.081.
  - HisToGene 0.012 and Hist2ST 0.006 in their hands.
  - The tumour task alone gave no gain.
- **External test:** fine-tuning beats training from scratch.

### DeepSpaCE: Monjo et al., Sci Rep 2022 (`monjo2022deepspace`). Partial.
- **Model:** VGG16 on spot crops (150% of the spot diameter worked best). Targets: SCTransform, then min-max. Loss: SmoothL1. Many augmentations. Semi-supervised noisy-student rounds.
- **Results:**
  - Within a section (random spot CV): ESR1 0.588, ERBB2 0.424, MKI67 0.219.
  - **Across patients: ESR1 drops to 0.32–0.36.**
  - Multi-task over 18k genes: mean 0.129, lower than 21-gene or 3-gene models.
  - Students improve imputation from 0.369 to 0.458.
- **Baselines:** a linear model on mean RGB, brightness and log(total UMI) sometimes explains genes (e.g. SPARC) as well as the CNN.
- **IHC validation:** ESR1 prediction vs IHC, r = 0.60.

### STimage: Tan et al., Nat Commun 2026 (`tan2026stimage`). Partial plus local supplement.
- **Model:**
  - 299 px tiles (best size among those tested) for 55 µm Visium spots. ResNet50 fine-tuned, or frozen foundation models (GigaPath, H-Optimus, Virchow2, UNI...).
  - **Negative-binomial output head**, with an ensemble of 30 seeds split into 5×5 groups.
  - Uncertainty decomposed into aleatoric (mean NB variance) and epistemic (variance of the means). Aleatoric dominates.
  - Vahadane stain normalisation helps. An ensemble of foundation models (FSTimage) is best.
- **Evaluation:**
  - Per-gene PCC; Moran's I; IoU of binarised (z>0) smoothed maps.
  - Leave-one-sample-out on 33 HER2+ samples; tests on fresh-frozen→FFPE, Xenium, TCGA (pseudobulk mean PCC 0.48), and a drug-response cohort (AUC 0.70 predicted vs 0.78 bulk).
  - Best in 27/33 samples.

### Path2Space: Shulman et al., Cell 2026 (`shulman2026ai`). Secondary (companion README and the Mol Biomed highlight; the Cell full text is embargoed).
- **Model:**
  - Frozen CTransPath (768-d), 224 px tiles, Macenko normalisation, tile QC.
  - A 2-layer ReLU MLP predicting about 14k genes (log counts), as an ensemble of 154 checkpoints from nested CV.
  - Optional KD-tree neighbour smoothing of the output.
- **Training data:** 14 TNBC patients (~56.6k spots), leave-one-patient-out CV.
- **Evaluation:**
  - External cohorts: HEST (4), Martinez (4), HTAN (7).
  - "**4,807 genes with PCC > 0.4** in both CV and external validation."
  - Clinical: TCGA SpatioTypes (DFS HR 2.04, replicated in METABRIC); chemo and trastuzumab response from spatial features, comparable to HER2 FISH.
- **Lesson:** a simple frozen-foundation-model + MLP pipeline can reach clinically useful slide-level biomarkers.

### HESpotEx: Yin et al., Nat Comput Sci 2026 (`yin2026hespotex`). Secondary (abstract, peer-review file and supplement; the main text is paywalled).
- **Model:** dual stream.
  - A graph-attention autoencoder over measured spot expression gives target embeddings.
  - An image encoder (QuiltNet) maps patches into that space.
  - A GCN decoder outputs up to 5,457 genes.
- **Targets:** CPM + log.
- **Evaluation:** PCC and KL divergence; MSE/MAE added at reviewers' request. Cross-section on Xenium CRC. Patient-level pseudobulk vs TCGA FPKM (patch predictions averaged).
- **Ablations (Fig. 4):**
  - QuiltNet > UNI ≈ CONCH > training from scratch.
  - **ComBat/Harmony batch correction did not help.**
  - Adding an scRNA reference was comparable or worse, and sensitive to the reference used.

---

## Spot-level regression: spatial context (graphs, transformers, multi-scale)

### Hist2ST: Zeng et al., Brief Bioinf 2022 (`zeng2022hist2st`). Full.
- **Model:**
  - 112 px patches; ConvMixer, then a transformer over all spots of the slide with coordinate embeddings, then GraphSAGE (k = 4 neighbours, 4 layers, combined via LSTM).
  - ZINB head + MSE + self-distillation over 5 augmentations. Adam lr 1e-5, 350 epochs.
- **Evaluation:** leave-one-*section*-out (other sections of the same patient are in training). Mean PCC over 785 genes. ARI of K-means clusters vs the pathologist.
- **Ablations:**
  - Without the transformer: −11%, about ST-Net level.
  - Without ConvMixer −4%; without GNN −2%; without distillation −1%.
  - Changing k changes results by <1.2%.

### HisToGene: Pang et al., bioRxiv 2021 (`pang2021histogene`). Secondary (earlier full read was dataset-focused; README; TCGN/SpatialBench descriptions).
- **Model:** 112 px patches, flattened and passed through a ViT over all spots of a slide with learnable x/y position embeddings (n_pos 64). 4 layers, dim 1024, lr 1e-5. Super-resolution by shifted patches.
- **Evaluation:** leave-one-section-out on HER2ST, 785 genes; PCC; clustering ARI.
- **Others' measurements:** median HVG PCC 0.077 (per TCGN), 0.012 aPCC (per HE2Gene).

### THItoGene: Jia et al., Brief Bioinf 2024 (`jia2024thitogene`). Partial.
- **Model:** dynamic convolution, Efficient-CapsNet, ViT with coordinate embedding, GAT (k = 4). 112 px. CPM + log targets.
- **Evaluation:** leave-one-section-out; per-section PCC; ARI.
- **Ablation:** without the capsule network, −0.095 (HER2+) and −0.076 (cSCC) PCC.

### TCGN: Xiao et al., Med Image Anal 2024 (`xiao2024tcgn`). Full (local bioRxiv preprint).
- **Model:** 112 px patches; ConvNeXt-like stem, CMT blocks (conv + attention), a GNN over *intra-patch* feature nodes (top_k 4), channel attention. MSE on 785 genes. Adam lr 1e-5.
- **Evaluation:** leave-one-out over 32 HER2+ sections; mean and median PCC over 785 genes; MSE.
- **Results:** median PCC 5% over Hist2ST; about 10× ST-Net's median PCC.
- **Ablation:** the CMT block gives the largest gain; GNN +4%.
- **Key observation (§4.4):** validation MSE keeps falling while validation median PCC *falls* after about epoch 16. **Choose checkpoints by validation PCC, not MSE.** Equal per-gene MSE weighting trades some genes against others.

### HGGEP (hypergraph): Brief Bioinf 2024 (`bib2024hypergraph`). Partial.
- **Model:** ShuffleNetV2, CBAM, ViT, a hypergraph over feature and coordinate distances (K = 3), LSTM fusion; MSE + ZINB.
- **Evaluation:** leave-one-section-out; PCC, SSIM, RMSE, ARI. About 5% over Hist2ST.

### TRIPLEX: Chung et al., CVPR 2024 (`chung2024accurate`). Full (arXiv).
- **Three views, all from a ResNet18 pretrained on pathology (Ciga):**
  - **Target:** the spot crop, 49 tokens, fine-tuned.
  - **Neighbour:** a 1120×1120 px region cut into a 5×5 grid of 224 px patches, frozen features, then a ViT with relative position encoding.
  - **Global:** frozen features of every spot in the slide, then a transformer with a sparse-conv positional encoding (APEG).
  - Fusion: cross-attention with the global token as query.
  - Loss: per-view MSE + distillation towards the fused prediction.
- **Evaluation:**
  - **PCC per gene within a slide, averaged over genes; multi-slide test sets averaged per slide.**
  - PCC(M) = mean over 250 top-expressed genes. PCC(H) = top 50 "highly predictive" genes, ranked by mean rank across CV folds.
  - Leave-one-patient-out (BC1, SCC); 8-fold patient-grouped CV (BC2); external Visium.
  - Early stopping on PCC(M).
- **Results:** PCC(M) BC1 0.314, BC2 0.206, SCC 0.374; external Visium 0.12–0.16.
- **Ablations on SCC (full model PCC(M) 0.374):**
  - Without target view 0.352; without neighbour view 0.330; without global view 0.358.
  - Global-view gain is larger elsewhere: BC1 0.266 → 0.314; Visium 0.087 → 0.136.
  - Fusion layer 0.374 vs concatenation 0.348 vs summation 0.341.

### EGN v1: Yang et al., WACV 2023 (`yang2023egnv1`). Partial (arXiv HTML; PDF saved locally).
- **Model:**
  - ViT backbone plus **exemplars**: the k = 9 nearest training windows *from other patients*, in a StyleGAN-encoder feature space.
  - An exemplar-bridging block injects the exemplars' expression into the tokens.
  - Loss: MSE + batch-PCC.
  - Targets: 250 highest-mean genes, log + min-max.
- **Metrics:** PCC@F/S/M = first quartile, median and mean of per-gene PCC (pooled over windows), plus MSE and MAE.
- **Result (STNet dataset, PCC@M):** backbone only 0.180 → with exemplars 0.202.

### EGNv2 / EGGN: Yang et al., Pattern Recognit 2024 (`yang2024egnv2`). Full (local PDF text extraction).
- **Model:** ImageNet ResNet18 features; a graph of windows (spatial neighbours) plus retrieved exemplars (6 is best); GraphSAGE backbone; a graph exemplar-bridging block.
- **Evaluation:** 4-fold CV (STNet dataset), 3-fold (10x). Batch size 1, i.e. one slide graph per step.
- **Results (STNet dataset, PCC@M ×10):**

  | Model | PCC@M ×10 |
  |---|---|
  | ST-Net | 0.93 |
  | ViT | 1.82 |
  | EGN | 2.02 |
  | GraphSAGE alone | 2.76–2.83 |
  | EGGN | **2.92** |

- **Ablations:**
  - Adding exemplar nodes improves every GNN tested.
  - Retrieval with ImageNet ResNet18 + L1 distance beats StyleEncoder, LPIPS and cosine.
- **Takeaway:** most of the gain over single-patch models comes from the *spatial graph*.

### MISO: Schmauch et al., Nat Commun 2025 (`schmauch2025deep`). Partial (PMC).
- **Model:**
  - H0-mini (ViT distilled from H-Optimus-0) features of 224 px tiles at 0.5 MPP (~112 µm); 14 px sub-patches for super-resolution.
  - **LAMIL**: local-attention MIL, where each spot attends to its k nearest neighbour spots. One transformer block, dim 1024.
  - **Loss: 1 − cosine(labels, predictions), computed per slide over all spots.** Raw counts.
  - **Teacher–student distillation:** the teacher's pseudo-labels train a student with MSE.
- **Evaluation:**
  - Per gene, per slide Pearson and Spearman, averaged over genes and samples.
  - Statistics: one-tailed t-test on Fisher z; bootstrap 95% CIs.
  - Gene set: top 100 genes by the noise ceiling Rmax.
  - Splits: repeated 80/20 splits; held-out cohort; HEST-1k (293 samples) out of domain; Xenium super-resolution checks.
- **Noise ceiling:** **Rmax = 1 − μ/σ²** (Poisson). It is the maximum achievable correlation given shot noise.
- **Ablations:**
  - Cosine loss vs MSE (MLP): Spearman 0.346 vs 0.293.
  - Neighbourhood k: k = 0 gives 0.347; k = 18 gives 0.365; k = 36 gives 0.369; plateau to k = 91.
  - **Distillation: 0.369 → 0.427.**
  - More diverse training data (PETACC8 → MOSAIC): HEST-1k 0.240 → 0.269.
- **Results:**
  - HER2ST: 0.223 vs EGNv2 0.168 (HVG 0.304, SVG 0.370).
  - Xenium at 7 µm: Spearman 0.21 vs iStar 0.145.

### STPath: Huang et al., npj Digit Med 2025 (`huang2025stpath`). Partial.
- **Model:** a spatial-transformer foundation model.
  - Each spot of a WSI is a token: Gigapath features + masked gene vector + organ/technology embedding.
  - Attention is E(2)-invariant and frame-averaged; coordinates bias the attention.
  - Trained with masked-expression regression on 928 WSIs (HEST-1k + STimage-1K4M), 38,984 genes.
- **Evaluation:** HEST-Bench PCC (top 50 HVG) and AMI of Leiden clusters; survival C-index; mutation AUC; bootstrap CIs.
- **Results:**
  - Best on 8/10 HEST datasets; +6.9% over UNI.
  - "Prompting" with a few measured spots helps a lot: LYMPH_IDC 0.070 → 0.293 with 20% of spots measured.

---

## Contrastive / retrieval

### BLEEP: Xie et al., NeurIPS 2023 (`arxiv2023bleep`). Partial.
- **Model:**
  - CLIP-style joint embedding of a ResNet50 image (224 px) and an MLP expression encoder; similarity-smoothed targets.
  - **Prediction = average of the k = 50 nearest reference spots** in the joint space.
  - k = 10 is worse (0.179 vs 0.217); single nearest neighbour is much worse (0.079).
- **Evaluation:** liver, 4 slices, 1 held out; mean r over marker genes, top-50 HEG and top-50 HVG.
- **Weakness:** predicted variance is underestimated.
- **Standing:** Xie 2026 ranks BLEEP first overall.

### mclSTExp: Min et al., Brief Bioinf 2024 (`min2024mclstexp`). Partial.
- **Model:** DenseNet121 patch encoder + a transformer over spot expression with learnable positional encoding; symmetric CLIP loss (λ = 0.5); retrieval with top-k spots weighted by inverse squared distance.
- **Evaluation:** leave-one-section-out; PCC on all considered genes and top-50 HEG; ARI/NMI.
- **Results:**
  - PCC(ACG): HER2+ 0.230 vs BLEEP 0.187; cSCC 0.324 vs 0.245.
  - Higher MSE than Hist2ST, i.e. good correlation but poorly calibrated scale.

### OmiCLIP / Loki: Chen et al., Nat Methods 2025 (`chen2025omiclip`). Partial.
- **Model:** CoCa visual–omics model trained on 2.2M Visium patch–"gene sentence" pairs (top-expressed gene symbols as text). Expression prediction (PredEx) is a similarity-weighted average of training spots, with no gradient training.
- **Evaluation:** PCC/MSE on 39 heart samples (best MSE in 28/39); Recall@k retrieval; alignment PCC; JS/SSIM for cell-type decomposition.

### FOCST: Huang et al., PLOS CB 2026 (`huang2026spatially`). Partial; some numbers inconsistent between the text and the summary.
- **Model:**
  - UNI image encoder (fine-tuned beats frozen beats ResNet50) + a GCN over a kNN spot graph (k = 4) for expression.
  - Transformer with GAT positional encoding; CLIP with smoothed targets.
  - Retrieval k-NN prediction; RMSE + ZINB auxiliary losses.
- **Ablations:** dropping ZINB is the largest drop; removing the positional encoder hurts.
- **Clinical:** trastuzumab response AUC 0.79.

### Magic (online self-distillation contrastive): Yan et al., Brief Bioinf 2025 (`yan2025spatial`). Full.
- **Model:** ViT-B/32 + scBERT gene encoder; EMA momentum self-distillation; image–gene matching loss; a separate decoder regresses 300 genes.
- **Evaluation:**
  - Alignment accuracy, i.e. top-1 match among 5–14 candidate spots.
  - Gene-level and spot-level PCC.
  - Random 70/30 split *of spots*, so this is not patient-level.
- **Results:** ~10% over TRIPLEX; no absolute numbers in the text.

---

## Generative

### PSSD: Zhang et al., Bioinformatics 2026 (`zhang2026pssd`). Partial.
- **Model:** UNI/CONCH features condition a **rectified-flow (flow-matching)** DiT over the gene vector. A gene-graph prior uses Gene2Vec + GO graph. Decoupled spatial and semantic flows with gated fusion. 100 Euler steps.
- **Evaluation:** leave-one-out; mean PCC on top-50 HVG/HEG.
- **Results:**
  - DLPFC HVG: 0.337 vs Stem (diffusion) 0.300, STFlow 0.313, TRIPLEX 0.236.
  - BC: 0.369 vs 0.348 / 0.361.
  - Visium HD: ≤0.04.
  - 8× faster inference than diffusion.
- **Caveat:** ablation gaps (0.01–0.03) are well within the standard deviations (0.06–0.18), and there are no significance tests.

### XFuse: Bergenstråhle et al., Nat Biotechnol 2022 (`bergenstrahle2022xfuse`). Secondary (earlier full read was dataset-focused; supplement tables local; author PDF now returns 404).
- **Model:** a generative model in which a latent tissue state (conv encoder/decoder over the image) sets pixel-level NB rates. Spot counts are the sum over the spot's pixels. Variational inference.
- **Evaluation:** spot hold-out imputation, leave-one-section-out prediction, comparison with ISH.
- **Status:** the baseline for super-resolution, superseded by iStar (~200× faster).

### GeneCodeR: Banh & Huang, bioRxiv 2021 (`banh2022genecoder`). Secondary (earlier full read was dataset-focused).
- Non-deep generative encoding (learned transformation matrices between image and expression), on GeoMx kidney ROIs.
- SpatialBench usability 15.9/31.
- Little architectural relevance for us.

---

## Super-resolution / cell level

### iStar: Zhang et al., Nat Biotechnol 2024 (`zhang2024istar`). Full (PMC author manuscript).
- **Model:**
  - Frozen HIPT (DINO, TCGA) hierarchical features (16 px = 8 µm sub-tiles inside 256 px tiles), stacked with RGB into 579 channels per pixel.
  - Per-superpixel MLP (4×256, leaky ReLU, ELU output).
  - **Weak supervision:** loss = (measured spot − *sum* of superpixel predictions inside the spot)².
- **Evaluation:**
  - RMSE and SSIM against Xenium-derived ground truth at 8–64 µm.
  - The authors say **PCC "had limited power"** at high resolution.
- **Speed:** ~200× faster than XFuse (9 min vs 1,969 min).

### iSCALE: Schroeder et al., Nat Methods 2025 (`schroeder2025scaling`). Partial.
- **Model:** an iStar-style frozen hierarchical ViT + MLP, trained on several small "daughter" Visium captures aligned to one large H&E (semi-manual RANSAC alignment).
- **Evaluation:** RMSE, SSIM and PCC at 8–64 µm vs Xenium. Out of sample: Spearman + χ² on binarised calls.
- **Results:** ~50% of genes reach r > 0.45 at 32 µm. iStar depends strongly on which capture it was trained on.

### GHIST: Fu et al., Nat Methods 2025 (`natmethods2025ghist`). Partial.
- **Model:** UNet3+ from scratch + HoVer-Net nuclei; predicts per-cell expression with cell-type, neighbourhood-composition and expression heads. In spot mode, cell predictions are summed within a spot (weak supervision).
- **Evaluation (HER2ST, 4-fold patient-level CV):**
  - PCC 0.16 (HVG 0.20, SVG 0.27), SSIM 0.10.
  - Comparators: ST-Net 0.14, DeepPT 0.11.
- **Evaluation (Xenium cells):** median PCC 0.6–0.7 on top SVGs, ~0 on non-SVGs.
- **Survival:** C-index 0.57 vs 0.55 for RNA-seq.
- **Checkpoint selection:** by validation rank of F1 + PCC.

### RedeHist: Zhong et al., bioRxiv 2024 (`zhong2024spatial`). Secondary (earlier full read was dataset-focused; this round only the abstract, since bioRxiv blocks automated fetches).
- Integrates an scRNA-seq reference to predict single-cell expression from histology, trained by deconvolving spots.
- iSCALE excluded it for poor performance. In the data-quality paper it scored 0.385 (Visium) vs 0.633 (Xenium), but not on held-out data.

### TESLA: Hu et al., Cell Syst 2023 (`hu2022deciphering`). Full (PMC author manuscript).
- **Not deep prediction.** Superpixel expression is an inverse-distance-weighted average of the 10 nearest *measured* spots, where the distance uses (x, y, RGB-derived z).
- **Requires measured ST at test time.**
- **Evaluation:** masked-spot hold-out median r 0.54–0.71 on SVGs; SSIM against IF protein (0.33 vs BayesSpace 0.08); TLS pixel AUC 0.905.

### TransformerST: Zhao et al., Brief Bioinf 2024 (`zhao2024innovative`). Partial.
- **Model:** a graph transformer over spots that **requires measured expression** at test time; the histology is auxiliary.
- **Evaluation:** domain-clustering ARI (DLPFC mean 0.564 vs STAGATE 0.502); super-resolution judged visually.
- **Relevance:** clustering and enhancement, not H&E-only prediction.
