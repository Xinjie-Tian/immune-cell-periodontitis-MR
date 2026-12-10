# STROBE-MR 逐项评分依据（8 篇全文逐条核对）

评分标准：0=未报告，1=部分报告，2=完整报告。
每一项依据均为所评全文的原文短句 + 章节定位；`Not found in full text` 表示全文确实未提及。
评分生成于 2026-12-08，源文本 `.workbuddy/pdftext/INC-01`～`INC-08.txt`（由纳入研究全文 PDF 提取）。

| 项 | 条目 | A01 Bi 2024 | A02 Chen 2024 | A03 Ye 2024 | A04 Bai 2024 | A05 Jia 2026 | A06 Chen C 2025 | A07 Song 2024 | A08 Zhu 2025 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 Title/abstract identifies MR design | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| 2 | 2 Introduction: background and exposure/outcome definitions | 2 | 2 | 2 | 2 | 1 | 1 | 1 | 1 |
| 3 | 3 Study design: one- or two-sample, direction, bidirectional | 1 | 2 | 2 | 2 | 2 | 2 | 1 | 2 |
| 4 | 4 Core assumptions: three instrumental-variable assumptions stated | 2 | 2 | 1 | 2 | 2 | 2 | 0 | 1 |
| 5 | 5 Data sources: GWAS, sample size, ancestry, sample overlap | 2 | 2 | 2 | 1 | 1 | 1 | 1 | 1 |
| 6 | 6 Exposure definition and measurement | 2 | 2 | 2 | 2 | 1 | 2 | 1 | 2 |
| 7 | 7 Outcome definition, case/control counts and source | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 2 |
| 8 | 8 Instrument selection: P threshold, clumping r2/kb, LD panel | 2 | 2 | 1 | 1 | 1 | 1 | 1 | 1 |
| 9 | 9 Instrument strength: F or R2, weak-instrument handling | 2 | 2 | 2 | 2 | 2 | 2 | 0 | 2 |
| 10 | 10 Statistical methods: primary, sensitivity, software/version | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 1 |
| 11 | 11 Multiple testing: correction, method, threshold | 2 | 2 | 2 | 0 | 0 | 2 | 0 | 2 |
| 12 | 12 Harmonisation: allele alignment, palindromic SNPs | 0 | 0 | 2 | 0 | 0 | 2 | 0 | 0 |
| 13 | 13 Descriptive results: IV count and variance explained per exposure | 2 | 1 | 1 | 1 | 1 | 1 | 1 | 0 |
| 14 | 14 Main results: estimates with 95% CI, multiple methods | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 1 |
| 15 | 15 Sensitivity: Q, Egger intercept, leave-one-out, MR-PRESSO | 1 | 2 | 2 | 2 | 2 | 2 | 1 | 2 |
| 16 | 16 Additional analyses: bidirectional/subgroup/MVMR/alternative outcome | 0 | 2 | 2 | 2 | 0 | 2 | 1 | 2 |
| 17 | 17 Key results summarised | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| 18 | 18 Limitations discussed | 2 | 2 | 2 | 2 | 2 | 1 | 1 | 2 |
| 19 | 19 Interpretation versus literature and clinical relevance | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| 20 | 20 Other: funding, data availability, conflicts of interest | 2 | 2 | 2 | 2 | 2 | 1 | 2 | 2 |

## 总分

| 研究 | 总分（max 40） |
|---|---:|
| A01 Bi 2024 | 34 |
| A02 Chen 2024 | 37 |
| A03 Ye 2024 | 37 |
| A04 Bai 2024 | 33 |
| A05 Jia 2026 | 29 |
| A06 Chen C 2025 | 34 |
| A07 Song 2024 | 21 |
| A08 Zhu 2025 | 30 |

---

## 逐篇逐项原文依据

### A01 Bi 2024（总分 34/40）

1. **[2分]** Title/Abstract: Causal relationship between immune cells and periodontitis: A Mendelian randomization study; This study employed Mendelian randomization (MR) analysis to explore potential causal relationships
2. **[2分]** Introduction: Periodontitis is a multifactorial inflammatory disease that results in the loss of supporting tissues around the teeth; MR utilizes genetic variants strongly associated with both the exposure factor (immune cells) and the outcome (periodontitis) as instrumental variables
3. **[1分]** Materials and methods 2.1 Study design: We employed a 2-sample MR analysis to assess the causal relationship between 731 immune cell characteristics and periodontitis; direction immune cells to periodontitis, no bidirectional analysis reported
4. **[2分]** Materials and methods 2.1 Study design: IVs in causal inference must adhere to 3 core assumptions: the relevance assumption... the independence assumption... and the exclusion restriction assumption
5. **[2分]** 2.2 The data source for the GWAS on periodontitis: GWAS ID ebi-a-GCST90018897... 348,926 European individuals (N case = 1740, N control = 347,186); 2.3: 3757 European individuals without overlapping cohorts
6. **[2分]** 2.3 The immunome-wide GWAS data source: 731 immune phenotypes, including absolute cell (AC) counts (n = 118), median fluorescence intensity (MFI) reflecting surface antigen levels (n = 389), morphological parameters (MP) (n = 32), and relative cell (RC) counts (n = 192)
7. **[2分]** 2.2 The data source for the GWAS on periodontitis: The summary statistics for GWAS on periodontitis were obtained from the IEU Open GWAS project with GWAS ID ebi-a-GCST90018897; N case = 1740, N control = 347,186
8. **[2分]** 2.4 Selection of IVs: the significance threshold for each IV for immune traits was set at 1 × 10−5; linkage disequilibrium [LD] r2 threshold < 0.001 within 10,000 kb distance; 1000 Genomes Project as a reference panel; For periodontitis, the significance level was adjusted to 5 × 10−8
9. **[2分]** 2.4 Selection of IVs: Phenotypic variance explained and F-statistics were computed for each IV to assess instrument strength and mitigate weak instrument bias... after removing IVs with low F-statistics (<10), 110 IVs for periodontitis were retained
10. **[2分]** 2.5 Statistical analysis: We used several methods, primarily the inverse variance weighting (IVW) method, with the weighted median method and the MR-Egger method as secondary methods; All analyses were conducted using R 4.3.1 software; MR package (version 0.4.3)
11. **[2分]** 2.4 Selection of IVs: False discovery rate (FDR) correction was conducted by applied q-value procedure, when FDR q < 0.15 was considered statistically significant
12. **[0分]** Not found in full text
13. **[2分]** 2.4 Selection of IVs: A total of 7 to 1786 independent immune phenotype IVs were identified, explaining an average of 0.240% (range 0.004%–3.652%) of variance for their respective immune traits
14. **[2分]** 3.1 Results: the initial estimation of the odds ratio (OR) for CD39 + activated CD4 regulatory T cell was 0.959 (95% CI = 0.933–0.985, P = 2.350 × 10−3, FDR = 0.112)
15. **[1分]** 2.5 Statistical analysis: Heterogeneity among selected IVs was evaluated using Cochran Q statistic... a significant intercept term indicates the presence of horizontal pleiotropy; 3.1 Results: the global test for MRP 10 ruled out the possibility of horizontal pleiotropy; leave-one-out only appears as LOO in Figure 1 legend
16. **[0分]** Not found in full text
17. **[2分]** Abstract: The study revealed significant causal effects (FDR < 0.15) between immune cells (B cells, maturation stages of T cells, Treg) and periodontitis
18. **[2分]** 4 Discussion: However, this study has certain limitations. The relatively lenient thresholds used in the experimental data may lead to some false-positive results... the data source for this experiment is from the European population, and the sample size is not large enough
19. **[2分]** 4 Discussion: Previous studies have demonstrated elevated concentrations of TREM-1 in saliva and gingival crevicular fluid from individuals with periodontitis; In clinical practice, monitoring Treg levels can be used to assess the severity of periodontitis
20. **[2分]** Front matter footnotes: This research was co-financed by the National Natural Science Foundation of China; The authors have no conflicts of interest to disclose.; All data generated or analyzed during this study are included in this published article

### A02 Chen 2024（总分 37/40）

1. **[2分]** Title: Causal role of immune cells in chronic periodontitis: a bidirectional Mendelian randomization study; Abstract: explore the bidirectional causal relationship between immune cell phenotypes and chronic periodontitis using a Mendelian randomization framework
2. **[2分]** Introduction: Periodontitis is the most common chronic inflammatory disease affecting humans; key immune cells such as neutrophils, macrophages, and lymphocytes; Mendelian randomization (MR) is an epidemiological method that employs genetic variation as an instrumental variable
3. **[2分]** Methods/Study design and data resource: Based on the STROBE-MR and a two-sample MR analysis; The study aims to establish the bidirectional causal relationship... treating each in turn as the exposure and the outcome
4. **[2分]** Methods/Study design and data resource: requiring that effective instrumental variables (IVs) meet three crucial criteria: 1) All selected IVs should be highly associated with the exposure; 2) All IVs must be independent of confounders; 3) All selected IVs should influence the outcome only through the exposure
5. **[2分]** Methods/Study design and data resource: GWAS summary statistics for chronic periodontitis were obtained from the Finnish database (K11_PERIODON_CHRON)... included 4,434 cases and 259,234 controls; The original GWAS of immune traits used data from 3,757 European individuals with no overlapping cohorts
6. **[2分]** Methods/Study design and data resource: 731 immune phenotypes, including absolute cell (AC) counts (n = 118), median fluorescence intensity (MFI) reflecting surface antigen levels (n = 389)...; imputed based on the Sardinian sequence reference panel... adjusting covariates (i.e., gender, age, and age squared)
7. **[2分]** Methods/Study design and data resource: using its latest version (R9), which included 4,434 cases and 259,234 controls. Cases were diagnosed with chronic periodontitis following ICD-10, excluding Chronic periodontitis, complicated
8. **[2分]** Methods/Selection of instrumental variables: we set the significance level for each immune trait's IVs at 1 × 10−5, excluding SNPs with an F-value < 10; clustering process was conducted (r2 < 0.001, physical window = 10,000 kb), where LD r2 was calculated based on the 1000 Genomes Project; For periodontitis, we adjusted the significance level to 5 × 10−6
9. **[2分]** Methods/Selection of instrumental variables: excluding SNPs with an F-value < 10; Detailed information on instrumental variables and calculation formulas can be found in Supplementary Tables S2 and S3
10. **[2分]** Methods/Statistical analysis: This study utilized five methods... MR-Egger regression, weighted median, inverse-variance weighted (IVW), simple mode, and weighted mode; IVW... designated as the primary analytical approach; All statistical analyses were executed using R software (version 4.3.1) and the TwoSampleMR package
11. **[2分]** Results/The effect of immune cell phenotypes on chronic periodontitis: subsequent to multiple test adjustments employing the False Discovery Rate (FDR) method, no immune trait emerged as significant at the 0.05 threshold
12. **[0分]** Not found in full text
13. **[1分]** Methods/Selection of instrumental variables: we identified 98 IVs related to immune cell phenotypes and 19 IVs related to periodontitis; variance explained per exposure not reported in full text
14. **[2分]** Results: the increase in Unswitched Memory B cells (OR = 0.90 [0.83,0.99], P = 0.024); The outcomes of the remaining methods, along with the sensitivity analysis, substantiated the robustness of the observed causal associations
15. **[2分]** Methods/Statistical analysis: Cochrane's Q test was applied, and funnel plots were used to illustrate symmetry; the MR-Egger intercept test and the MR pleiotropy residual sum and outliers (MR-PRESSO) global test were conducted; a leave-one-out analysis was performed
16. **[2分]** Methods/Study design and data resource: The study aims to establish the bidirectional causal relationship; Results: In the reverse MR analysis, at a significance level of 0.05, 33 potential immune cell phenotypes were affected
17. **[2分]** Abstract: Predominantly using the IVW method, 26 distinct immune phenotypes were identified as potentially influencing periodontitis (P < 0.05). Conversely, periodontitis potentially affected 33 different immune phenotypes (P < 0.05)
18. **[2分]** Discussion: This study also has several limitations. The genetic data and aggregate statistics used primarily originate from European populations, which may not be applicable to all groups
19. **[2分]** Discussion: Previous observational studies have supported the findings of our current research; the results of this study also have significant clinical implications... may facilitate the development of predictive biomarkers
20. **[2分]** Funding: There is no funding to report.; Availability of data and materials: Datasets supporting the conclusions of this article are available in the Finngen and GWAS Catalog repository; Competing interests: The authors declare no competing interests

### A03 Ye 2024（总分 37/40）

1. **[2分]** Abstract: The present study incorporated genetic proxies identified through genome-wide association studies for circulating immune cells and periodontitis into a comprehensive Mendelian randomization (MR) framework
2. **[2分]** Introduction: Periodontitis is a highly prevalent disease that affects a considerable percentage of the population; Systemic immunological alternations, such as circulating immune cells, play a crucial role in the initiation and progression of periodontitis; MR investigates the causal relationships between risk factors and diseases by exploiting genetic variants as instrumental variables
3. **[2分]** Results: We utilized summary statistics from publicly available genome-wide association studies (GWASs) to perform both univariable MR (UVMR) and multivariable MR (MVMR) analyses; we replicated the UVMR analysis... and subsequently conducted subgroup and reverse MR analyses
4. **[1分]** Results/Figure 1: Overview of the process and principal assumptions of MR, with Assumption 1, Assumption 2, Assumption 3; Materials and methods: SNPs with F-statistics <10 would be removed based on the first MR assumption... to support the third MR assumption; the three assumptions are referenced/labelled but not explicitly stated in the text
5. **[2分]** Table 1 Characteristics of the GWAS data for MR: Circulating immune cells 2020 563,946 15 European BCC; Periodontitis 2019 35,096 (12,251/22,845) 10.8 European GLIDE; Materials and methods/Data source: To maintain the homogeneity within the target group and minimize overlap... Populations from the Latin American and UK Biobank were excluded from the periodontitis dataset
6. **[2分]** Materials and methods/Data source: Summary-level data on 17 circulating immune cells were obtained from large-scale GWAS conducted by the Blood Cell Consortium (BCC) and the Sardinian cohort; Table 1 gives unit nl and µg for exposures
7. **[2分]** Table 1: Periodontitis 2019 35,096 (12,251/22,845) 10.8 European Event GLIDE; Chronic periodontitis (FinnGen) 2023 263,668 (4434/259,234); Additional files: Case definition and exclusion criteria in included genome-wide association studies (GWASs)
8. **[1分]** Materials and methods/Data source: We initially filtered the p-values of the SNPs, followed by the selection of independent SNPs using the linkage disequilibrium approach; A rigorous threshold of p < 1 × 10−9 was applied... (as in the BCC consortium)... p < 1 × 10−6... loosen it at p < 5 × 10−6; r2/kb and LD panel not reported
9. **[2分]** Results: a total of 1940 SNPs were selected as IVs in the present study; The F-statistics ranged from 28.67 to 220.07, indicating a low risk of weak instrument bias; Materials and methods: R2 and F-statistics were introduced... SNPs with F-statistics <10 would be removed
10. **[2分]** Materials and methods/Univariable Mendelian randomization: the IVW method was performed as the primary analysis, and four alternative MR methods, including weighted median, maximum likelihood, MR-Egger, and MR-PRESSO global test were employed for sensitivity testing; R software (version 4.3.1), TwoSampleMR (version 0.5.7), MRPRESSO (version 1.0)
11. **[2分]** Results/TWAS reveals key crosstalk genes: After Bonferroni correction (p < 6.27 × 10−6), we identified 658 of 3081 characteristics significantly associated with neutrophils; Limitations: none of the results satisfied the Bonferroni correction (p < 0.05/17 traits = 0.003)
12. **[2分]** Materials and methods/Data source: Palindromic and ambiguous SNPs were eliminated throughout the harmonization processes to ensure the reliability and validity of causal inference
13. **[1分]** Results: a total of 1940 SNPs were selected as IVs in the present study; The F-statistics ranged from 28.67 to 220.07; Materials and methods: The R2 and F-statistics were introduced to demonstrate the degree of genetic variation explained; per-exposure R2 not given in text
14. **[2分]** Results/Estimated effects of circulating immune cells on periodontitis risk: odds ratio (OR): 1.09, 95% confidence interval (CI): 1.01–1.17, p = 0.030 for natural killer T (NKT) cells... which were further supported by the maximum likelihood and MR-PRESSO
15. **[2分]** Results: The MR-Egger regression revealed no evidence of horizontal pleiotropy (p-values for intercept >0.05); significant heterogeneity was detected in two traits; the leave-one-out analysis showed no influential SNPs; Materials and methods: MR-Radial... would detect and remove outlier SNPs
16. **[2分]** Abstract: Univariable MR, multivariable MR, subgroup analysis, reverse MR, and Bayesian model averaging (MR-BMA) were utilized; Results: A replication UVMR of three subgroups of periodontal diseases... Reverse MR revealed no indication of reverse causality
17. **[2分]** Abstract: the MR study indicated a causal association between circulating neutrophils, natural killer T cells, plasmacytoid dendritic cells, and an elevated risk of periodontitis. MR-BMA analysis revealed that neutrophils were the primary contributors to periodontitis
18. **[2分]** Discussion/Strengths and limitations: However, some limitations should be addressed when interpreting the results. To begin with, a need for GWAS databases hampered more comprehensive and precise analyses
19. **[2分]** Discussion: Similar to our findings, previous research revealed more NKT recruited in periodontitis tissues; Abstract: These findings hold promise for early diagnosis, risk assessment, targeted prevention, and personalized treatment of periodontitis
20. **[2分]** Additional information/Funding: funder and grant reference table with The funders had no role in study design; Competing interest: The authors declare that no competing interests exist.; Data availability: The data generated or analyzed during this study are available in this published article and its supplementary information files

### A04 Bai 2024（总分 33/40）

1. **[2分]** Title: Leveraging genetics to investigate causal effects of immune cell phenotypes in periodontitis: a mendelian randomization study; Abstract: Mendelian randomization offers a novel approach to reveal causality and address potential confounding factors
2. **[2分]** Introduction: Periodontitis(PD) is an inflammatory disease caused by the imbalance of local microbial communities...; Immune cells are a key component of the body's natural defense against foreign invaders... MR, leveraging genetic variants as instrumental variables, allows for the exploration of causal relationships between exposures and outcomes
3. **[2分]** Abstract/Methods: This two-sample Mendelian randomization study assessed the causal relationship between 731 immune cell phenotypes and periodontitis; 2.2: a reverse MR analysis of PD and immune cells was performed; 4 Sensitivity analysis: we performed inverse MR analysis
4. **[2分]** 2.2 Instrumental variable selection: Selection of IVs adhered to three hypotheses: (1) the correlation hypothesis, indicating a strong correlation between IVs and immune cell traits; (2) the exclusivity hypothesis...; (3) the independence hypothesis
5. **[1分]** 2.1 Data sources: The dataset for PD in this study was obtained from the OpenGWAS database, focusing on European samples... 3,046 European adults diagnosed with PD and a control sample of 195,395 European adults; summary statistics for 731 immune traits were obtained from the GWAS catalog database; sample overlap not reported
6. **[2分]** 2.1 Data sources: These immunophenotypes covered various parameters, including absolute cell (AC) counts (n = 118), median fluorescence intensity (MFI) reflecting surface antigen levels (n = 389), morphological parameters (MP) (n = 32), and relative cell (RC) counts (n = 192)
7. **[2分]** 2.1 Data sources: focusing on European samples... The study encompassed 3,046 European adults diagnosed with PD and a control sample of 195,395 European adults, retrieved from GWAS data
8. **[1分]** 2.2 Instrumental variable selection: IVs, chosen based on genome-wide significance (p =1×10−5) and conditions of chain imbalance threshold (r2 = 0.001, kb = 10,000), underwent further refinement; LD reference panel not reported in full text
9. **[2分]** 2.2 Instrumental variable selection: To exclude the effect of bias of weak IVs, the F statistic of each IV was calculated, with IVs having F < 10 being excluded, and only those with F > 10 included for MR analysis
10. **[2分]** 2.3 Statistical analysis: primarily conducted using R software (version 4.3.2), MRPRESSO (1.0), and Two Sample MR (0.5.8). MR analysis utilized inverse variance weighting, weighted median and MR-Egger methods; Heterogeneity... assessed using Cochran's Q test; MR-PRESSO; Leave-One-Out Analysis
11. **[0分]** Not found in full text
12. **[0分]** Not found in full text
13. **[1分]** 3.1 Instrumental variable result: A total of 559 SNPS were included in the two-sample MR analysis based on the SNPS screening criteria; variance explained per exposure not reported
14. **[2分]** 3.2 Causal relationship between immune cells and PD: CD127 on CD28− CD8br, Treg (OR = 0.928, 95% CI = 0.869-0.991, p = 0.027); Results of MR analysis using a random effects model with the IVW method identified 14 immune cell characteristics...; Figure 2 includes IVW, MR-Egger, Simple mode, Weight Median, and Weight Mode
15. **[2分]** 4 Sensitivity analysis: we found no significant heterogeneity across the selected IVs; the intercept from MR-Egger regression was not statistically significant (p > 0.05); MR-PRESSO analyses showed no significant outliers were detected; Leave-one-out analysis showed that the significant causality had no change or reversal
16. **[2分]** 2.2 Instrumental variable selection: In this study, a reverse MR analysis of PD and immune cells was performed to screen eligible IVs at a threshold of p =5×10−6; 4 Sensitivity analysis: we performed inverse MR analysis to screen for 25 immune cell phenotypes causally associated with PD, which showed that there was no significant correlation (p > 0.05)
17. **[2分]** Abstract/Results: 14 immune cell phenotypes showed potential positive causal associations with periodontitis risk (p < 0.05)... while 11 immune cell phenotypes exhibited potential negative causal associations (p < 0.05)
18. **[2分]** 5 Discussion: It is necessary to acknowledge that there are several limitations to this study. Firstly, given that this study relies on data from a European-origin population, it is important to consider the potential impact of population stratification
19. **[2分]** 5 Discussion: Our findings align with previous studies indicating that CCR2 has a significant inflammatory effect in periodontal tissues; 6 Clinical implications and future directions: understanding the implications of immune cell phenotypes on PD is essential for developing targeted interventions and precision medicine
20. **[2分]** Funding: This research was funded by the National Natural Science Foundation of China (grant number 62171077); Data availability statement: Publicly available datasets were analyzed in this study; Conflict of interest: The authors declare that the research was conducted in the absence of any commercial or financial relationships that could be construed as a potential conflict of interest

### A05 Jia 2026（总分 29/40）

1. **[2分]** 标题「基于孟德尔随机化探讨 731 种免疫细胞表型与牙周炎的因果关系」；摘要「进行双样本 MR 分析」（标题与摘要）
2. **[1分]** 引言「慢性牙周炎（chronic periodontitis，CP）是一种由菌斑微生物与宿主免疫系统之间复杂的相互作用引起的慢性炎症性疾病」「近期在一项大规模全基因组关联研究中通过流式细胞术分析鉴定出人类血液中731种免疫细胞表型」；暴露/结局定义仅在1.1研究设计「将731个免疫细胞表型分别作为暴露因素…CP作为结局变量」
3. **[2分]** 1.1研究设计「基于双样本 MR 分析，将731个免疫细胞表型分别作为暴露因素…CP作为结局变量」；讨论「仅进行单向 MR 分析，虽利用遗传变异时序性规避反向因果」
4. **[2分]** 1.1研究设计「IVs 必须满足三个关键假设：（1）关联性假设，SNPs 与暴露因素之间是强相关的；（2）独立性假设，SNPs 与混杂因素之间是独立的；（3）排他性假设，SNPs 只能通过暴露因素对结局产生作用」
5. **[1分]** 1.2 GWAS数据来源「731个免疫细胞表型的GWAS数据（GCST0001391到GCST0002121）来自公开的GWAS Catalog数据库…包括3757例欧洲个体」「CP的GWAS数据（GCST90018897）来自IEU数据库…348926名欧洲个体（CP=1740，对照=347186）」；未报告样本重叠
6. **[1分]** 引言「通过流式细胞术分析鉴定出人类血液中731种免疫细胞表型，包括多种免疫细胞及其表型」；1.2仅给出GWAS登录号，未细化各暴露表型的测量单位
7. **[2分]** 1.2 GWAS数据来源「CP 的 GWAS 数据（GCST90018897）来自 IEU 数据库…348926名欧洲个体（CP=1 740，对照=347186），包括19 070 637个 SNPs」
8. **[1分]** 1.3有效工具变量「SNPs 阈值设置为P＜1.0×10-5，基因之间强连锁不平衡（LD）的R2＜0.001，两个基因间物理距离＞10 000 kb」；未明示LD参考面板
9. **[2分]** 1.3有效工具变量「去除 F 检验值＜10 的 SNPs…当 F＞10 时，工具变量的偏倚可控制在10%以内，显著降低弱工具变量导致的估计偏倚」
10. **[2分]** 1.4「使用四种 MR 方法来评估…随机效应逆方差加权法、MR-Egger回归法、加权众数和加权中位数法」；1.5「所有分析均使用 R（V4.3.1）软件的‘TwoSample MR’包进行」
11. **[0分]** Not found in full text
12. **[0分]** Not found in full text
13. **[1分]** 图2森林图列出各表型的SNP数（如FSC-A on B cell为12、IgD-CD27-B cell Absolute Count为13等）；未报告各暴露的解释方差
14. **[2分]** 2.1「总 B 细胞（OR=1.08, 95%CI=1.02~1.14，P=0.009）…IgD-CD27-B细胞（OR=0.95, 95%CI=0.91~0.99）」；图1/2含IVW、MR-Egger、加权中位数、加权众数四种方法结果
15. **[2分]** 1.5「应用 Cochran Q 检验和留一法交叉验证进行异质性检验…采用 MR-Egger 截距和 MR-PRESSO 法评估水平多效性」；2.1「LOO-CV 和 MR-PRESSO 也未发现离群值，结果稳定」
16. **[0分]** Not found in full text
17. **[2分]** 摘要结论「4种免疫细胞表型及总B细胞、总CD39+CD4+T细胞与CP之间具有因果关系」；讨论末段「综上所述，本研究提示总B细胞…与CP之间存在潜在因果关系」
18. **[2分]** 讨论「但存在一定局限性：数据源于欧洲人群，外推需谨慎；使用较宽松的阈值可能增加假阳性风险；仅进行单向 MR 分析」
19. **[2分]** 讨论「本研究结果显示，B细胞是CP发病的危险因素，与以往研究结果一致」；摘要「为 CP 的致病机制及其早期预防治疗提供了一定的新见解」
20. **[2分]** 文首「基金项目：郑州市医疗卫生领域科技创新指导计划项目（2024YLZDJH237）」；1.2「所有使用的数据都已在公共领域」；文末「利益冲突 所有作者均声明不存在利益冲突」

### A06 Chen C 2025（总分 34/40）

1. **[2分]** 标题「牙周炎与免疫细胞的双样本双向孟德尔随机化及免疫相关基因表达」；中文摘要「本研究采用双样本双向孟德尔随机化分析」
2. **[1分]** 前言「牙周炎是一种慢性炎症性疾病，其病理基础在于牙菌斑微生物与宿主免疫系统之间的复杂互动」「本研究旨在采用双样本双向孟德尔随机化分析，探讨牙周炎与731种免疫细胞表型间的因果关联」；暴露与结局的具体操作定义见材料与方法3
3. **[2分]** 材料与方法1研究设计「本研究采用双向MR分析方法深入挖掘GWAS数据」；3.1「本研究中，同时对 PD 和免疫细胞表型进行了反向 MR 分析」
4. **[2分]** 3.1工具变量选择「IV 的选择满足3 个关键假设：①相关性假设…②排他性假设…③独立性假设」
5. **[1分]** 材料与方法2「本研究使用的牙周炎 GWAS 数据来自欧洲人群 FinnGen 项目…包含246355个样本（3837例牙周炎病例和242518例对照病例）」「免疫细胞表型的汇总统计数据…源自GWAS目录数据库…3757名欧洲撒丁岛居民」；未报告样本重叠
6. **[2分]** 材料与方法2「免疫表型涵盖四类参数：绝对细胞计数（AC,n=118）、表面抗原中位荧光强度（MFI,n=389）、形态学参数（MP,n=32）及相对细胞计数（RC,n=192）」
7. **[2分]** 材料与方法2「包含246355个样本（3837例牙周炎病例和242518例对照病例）」；结果1「牙周炎表型数据选自芬兰FinnGen项目（ID:finngen_R10_K11_PERIODON_CHRON）」
8. **[1分]** 3.1「根据全基因组显著性（P=1×10-6）和连锁不平衡阈值条件（r2=0.001，kb=10000）选择的Ⅳ经过进一步细化」；未明示LD参考面板
9. **[2分]** 3.1「计算了每个Ⅳ的 F 统计量，F >10 认为工具变量没有弱变量偏倚…排除 F <10 的Ⅳ」；结果1「F 值范围均 >10」
10. **[2分]** 3.2「MR 分析采用逆方差加权法（IVW）、加权中位数（WM）和 MR-Egger 方法，简单模式、加权模式和 MR-PRESSO」「单变量 MR 分析调用 TwoSampleMR 与 MendelianRandomization 程序包，异常值检测则通过 MRPRESSO 包完成」；摘要「R（V.4.3.3）」
11. **[2分]** 结果2「共发现16 种免疫细胞表型对牙周炎具有显著因果关系（PFDR<0.05）」；英文缩写表「PFDR PerFamilyDiscoveryRate 每组发现率调整」
12. **[2分]** 3.2「为确保暴露和结果SNP 之间的等位基因比对…剔除模棱两可的 SNPs 及回文序列中等位基因不相容或中等等位基因频率的 SNPs」
13. **[1分]** 结果1「共有2120 个SNPs 被纳入双样本MR 分析，F 值范围均 >10」；未报告各暴露的解释方差
14. **[2分]** 结果2「树突状细胞组的Plasmacytoid DC AC（OR = 1.186，95%CI =（1.027-1.370），PFDR = 0.041）」；结果3反向MR亦给出OR及95%CI
15. **[2分]** 3.3敏感性分析「异质性通过IVW方法中的Cochran's Q检验…多效性则是通过MR-Egger回归中的截距…采用MR-PRESSO方法识别并校正遗传多效性…‘留一法’敏感性分析」
16. **[2分]** 3.1「本研究中，同时对 PD 和免疫细胞表型进行了反向 MR 分析，以确定正向结果的准确性」；结果3「为了验证正向分析的可靠性和稳定性，我们进行了反向MR分析」
17. **[2分]** 中文摘要结论「‘Sw mem AC’…等16 种免疫细胞表型与牙周炎之间可能具有较为显著的潜在因果关系」；结论章节第1条
18. **[1分]** 讨论「体外 PCR 验证的样本数量相对有限，个别样本的特异性可能影响总体统计效能」；未系统讨论MR本身的局限性
19. **[2分]** 讨论「大量学者研究发现B 细胞亚群在牙周炎病理生理进程中发挥着复杂而关键的作用…本研究通过孟德尔随机化分析从因果层面进一步证实」；结论「为基于免疫调节的牙周炎精准治疗提供了新的分子靶点和策略」
20. **[1分]** 材料与方法2「由于本研究使用的是汇总级统计数据，无需额外的伦理批准」；5.1「机构伦理委员会审批通过（批号[2024]053）」；未见基金资助与利益冲突声明

### A07 Song 2024（总分 21/40）

1. **[2分]** 摘要「运用逆方差加权法进行两样本孟德尔随机化（TSMR）分析」；关键词「孟德尔随机化」；标题未标明MR
2. **[1分]** 引言「慢性肾病被定义为出现超过3个月的肾脏结构或功能异常，并对机体健康产生影响」「同时使用孟德尔随机化…筛选慢性肾病与牙周炎的共同循环免疫细胞致病因素」；暴露/结局赋值见摘要「以OPEN GWAS数据库中731种免疫细胞表型和91种炎症蛋白为暴露因素」
3. **[1分]** 摘要「用公开的慢性肾病与牙周炎全基因组关联研究（GWAS）汇总数据集为结局变量…进行两样本孟德尔随机化（TSMR）分析」；资料和方法5「所有全基因组关联研究数据均来自GWAS Summary Statistics数据库」；未开展双向MR
4. **[0分]** Not found in full text
5. **[1分]** 资料和方法5「GWAS-ID：牙周炎finn-b-K11_PERIODON_CHRON，慢性肾病ebi-a-GCST003374」「获取731个免疫细胞表型和91种炎症蛋白数据」；未报告GWAS样本量、祖先来源及样本重叠
6. **[1分]** 摘要「以 OPEN GWAS 数据库中 731 种免疫细胞表型和 91 种炎症蛋白为暴露因素」；资料和方法5「根据标号‘GCST90001391-GCST90002121’和‘GCST90274758-GCST90274848’获取731个免疫细胞表型和91种炎症蛋白数据」
7. **[1分]** 资料和方法5「通过关键词（Periodontitis 和 Chronic Kidney Disease）于2023年9月2日进行检索，获取疾病表型数据集（GWAS-ID：牙周炎finn-b-K11_PERIODON_CHRON，慢性肾病ebi-a-GCST003374）」；未报告GWAS病例/对照数
8. **[1分]** 资料和方法5「设置P值（P<5.0×10-8），为避免连锁不平衡（LD）偏倚…LD须满足以下条件：r2<0.001、遗传距离为10 000 kb」；未明示LD参考面板
9. **[0分]** Not found in full text
10. **[2分]** 资料和方法5「采用逆方差加权法（IVW）、加权中位数法、MR-Egger回归法、简单模式和加权模式进行TSMR分析。以IVW推断因果关系」；资料和方法6「采用SPSS 26.0统计软件和R4.1.0软件…进行数据分析」
11. **[0分]** Not found in full text
12. **[0分]** Not found in full text
13. **[1分]** 表8「CD64+单核细胞绝对计数…SNP（个）6、8」；未报告各暴露的解释方差
14. **[1分]** 表8「CD64+单核细胞绝对计数 慢性肾病 HR值（95%CI）1.11（1.02~1.19），P值0.014」；仅报告IVW单一方法结果
15. **[1分]** 资料和方法5「根据MR-Egger回归法和加权中位数法的结果判断因果关系是否稳健，以及是否存在异质性」；未报告Cochran Q统计量、Egger截距、留一法或MR-PRESSO
16. **[1分]** 表7「不同肾功能对牙周炎发病率作用的亚组分析」；讨论「牙周炎与慢性肾病发病率呈双向正相关」（回归双向）；MR部分未做双向或多变量分析
17. **[2分]** 摘要结论「慢性肾病与牙周炎的发病率呈正相关…两者共同的发病机制涉及循环系统中CD64+单核细胞」
18. **[1分]** 讨论「横断面调查只能提示两种表型之间存在相关性，不能确定因果关系」；「其能否作为治疗靶点尚需进一步实验阐明」
19. **[2分]** 讨论「大量流行病学研究显示，慢性肾病患者中牙周炎的流行率和严重程度均有所增加」；「针对慢性肾病人群的治疗也需考虑其口腔卫生状况…循环CD64+单核细胞数量是预测牙周疾病发生概率的潜在生物标志物」
20. **[2分]** 文首「基金项目：北京市医院管理中心创新梦工厂（202133）；首都临床诊疗技术研究及转化应用专项重点课题…」；文末「利益冲突 所有作者声明不存在利益冲突」；资料和方法1「可通过…网站免费获取」

### A08 Zhu 2025（总分 30/40）

1. **[2分]** Title 'Causal network between periodontitis and systemic inflammation: Triangulating evidence from Mendelian randomization and sequencing datasets'; Abstract 'we investigated the connection... using bidirectional Mendelian randomization (MR)'
2. **[1分]** Introduction 'Periodontitis, an inflammatory condition, results from the immune response to pathogenic microorganisms' and 'This study investigates the connection between periodontitis and systemic inflammation'; exposure/outcome assignment only in 2.1 Study design 'causality between periodontitis and 731 immune cell phenotypes or 91 circulating inflammatory proteins'
3. **[2分]** 2.1 Study design 'This study employed bidirectional two-sample MR to investigate causality between periodontitis and 731 immune cell phenotypes or 91 circulating inflammatory proteins. Using a two-step MR analysis...'
4. **[1分]** Introduction 'MR infers causality while controlling for confounders such as smoking and eliminating reverse causality risks'; the three explicit IV assumptions were not listed in the full text
5. **[1分]** 2.2 Data sources 'GWAS summary statistics for periodontitis comprised 12,289 cases and 22,326 controls of European descent' and 'GWAS data for 91 circulating inflammatory proteins (n=14,824) and 731 immune cell phenotypes (n=3757)'; sample overlap not reported
6. **[2分]** 2.2 Data sources 'The total of 731 immune cell phenotypes encompass 118 absolute cell counts (AC), 389 surface antigen-associated medial fluorescence intensity (MFI) measurements, 32 morphological parameters, and 192 relative counts'
7. **[2分]** 2.2 Data sources 'GWAS summary statistics for periodontitis comprised 12,289 cases and 22,326 controls of European descent' (GLIDE consortium); validation cohort 'ncase = 33798, ncontrol = 378383' (FinnGen R10)
8. **[1分]** 2.3 Selection of IV 'we selected SNP with gradient thresholds (p < 5 × 10−8, p < 5 × 10−7, p < 1 × 10−6, p < 5 × 10−6)' and 'filtering for pairwise r2 <0.01 within 10,000-kb linkage disequilibrium windows'; LD panel not stated
9. **[2分]** 2.3 Selection of IV 'excluding weak IV (F value < 10)'; 2.4 'In addition, we performed power calculations'
10. **[1分]** 2.4 'Five MR methods were utilized, with particular emphasis on the inverse-variance weighted (IVW) method' and 'All analyses were conducted using the TwoSampleMR and MR-PRESSO R packages'; software version not stated
11. **[2分]** Discussion 'None of the results passed Bonferroni correction (p > 0.05/91 or 731), potentially inflating Type I errors'; 2.6 'p values adjusted using the Benjamini–Hochberg method at a cutoff of 0.05'
12. **[0分]** Not found in full text
13. **[0分]** Not found in full text
14. **[1分]** Results 3.2.1 'the total expression of CD123 in plasma was defined as a protective factor for periodontitis (IVW p=0.041, OR=0.970)'; 2.8 'Odds ratios (OR) with 95% CI were used to identify risk (OR>1) or protective factors (OR<1)'; per-estimate 95% CI only in supplementary Tables S3–S7
15. **[2分]** Abstract 'we utilized sensitivity analyses, including the MR-PRESSO outlier test, MR Egger intercept, Cochran’s Q statistic, Steiger filter, and leave-one-out analysis'; 2.4 same
16. **[2分]** Abstract 'we also analyzed the interplay... through a two-step mediation analysis' and 'bidirectional Mendelian randomization (MR)'; 2.6–2.7 sequencing datasets and animal models
17. **[2分]** Abstract Conclusions 'This study underscores the close connection between periodontitis and systemic inflammation, laying the groundwork for targeted immunotherapy against periodontitis'; section 5 CONCLUSIONS
18. **[2分]** Discussion 'However, limitations include the use of genetic data from European populations, limiting generalizability, and the restricted number of IV, which may affect the validity of causality. None of the results passed Bonferroni correction...'
19. **[2分]** Discussion 'Unlike previous MR studies on periodontitis, our study offers several key advantages...' and 'consistent with reports showing CD8+ T cells secrete CXCL10...'; Abstract 'supporting the link between periodontitis and systemic diseases'
20. **[2分]** Funding information 'Applied Basic Research Project of the Sichuan Science and Technology Department...'; 'DATA AVAILABILITY STATEMENT The data that support the findings of this study are openly available...'; 'CONFLICT OF INTEREST STATEMENT The authors declare that they have no competing interests.'
