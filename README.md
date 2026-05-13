# WES Somatic Mutation Analysis Pipeline

GATK Best Practices 기반 WES Somatic Mutation 분석 파이프라인 — HCC1395 유방암 세포주

---

## 개요

유방암 세포주(HCC1395)의 WES(Whole Exome Sequencing) 데이터를 활용해 somatic mutation 탐지 파이프라인을 직접 구축하고, TCGA-BRCA 코호트(10,295명)와 비교 분석한 개인 실습 프로젝트.

NGS 분석 3단계 구조(Primary → Secondary → Tertiary)를 따랐으며, GATK Best Practices를 기준으로 구성

---

## 데이터

| Sample | SRA Accession | Description |
|--------|--------------|-------------|
| Tumor | SRR1517848 | HCC1395 유방암 세포주 (WES) |
| Normal | SRR1517849 | HCC1395BL 매칭 정상 세포주 (WES) |
| Cohort | TCGA-BRCA MAF | GDC open access, 10,295명 |

- Reference genome: hg38 (UCSC)
- dbSNP: dbSNP138 (hg38 chr prefix)
- Gene annotation: GENCODE v44

---

## 파이프라인 구성

### Primary Analysis
| Step | Tool | Version |
|------|------|---------|
| Quality Control | FastQC | 0.12.1 |
| Adapter Trimming | Trimmomatic | 0.40 |

### Secondary Analysis
| Step | Tool | Version |
|------|------|---------|
| Alignment | BWA-MEM | 0.7.19 |
| BAM Processing | samtools | 1.23.1 |
| Mark Duplicates | Picard | 3.4.0 |
| BQSR | GATK | 4.6.2.0 |
| Variant Calling | GATK Mutect2 | 4.6.2.0 |
| Variant Filtering | GATK FilterMutectCalls | 4.6.2.0 |

### Tertiary Analysis
- VCF 파싱 및 변이 유형 분류
- GENCODE v44 기반 유전자 어노테이션
- 드라이버 유전자 변이 확인
- TCGA-BRCA 코호트 비교 (드라이버 유전자 빈도, TMB)

---

## 주요 결과

**Single Patient WES (HCC1395)**
- PASS somatic mutation: 2,271개 (GATK Best Practices 기준)
- SNV 비율: 96%
- 주요 SNV 패턴: C>T
- 드라이버 유전자 변이: PIK3CA (chr3:179204486, C>A), MAP3K1 (chr5:56881616, G>A)
- BQSR 적용 후 false positive 125개 (-5.2%) 감소

**TCGA-BRCA Cohort (n=10,295)**
- 전체 변이: 3,600,963개
- 상위 드라이버 유전자: TP53 (38%), PIK3CA (14%)
- TMB 중앙값: 94 mutations/patient

---

## 파일 구조

```
WES-somatic-mutation-pipeline/
├── notebooks/
│   └── analysis.ipynb      # Tertiary Analysis (VCF 파싱, 코호트 비교)
├── scripts/
│   └── pipeline.sh         # Primary + Secondary Analysis (bash)
├── results/
│   └── figures/            # 시각화 결과
└── README.md
```

---

## 실행 방법

### 환경 설정
```bash
conda create -n wes_env -c bioconda -c conda-forge \
    fastqc trimmomatic bwa samtools picard gatk4 -y
conda activate wes_env
```

### 파이프라인 실행
```bash
# 경로 설정 후 실행
bash scripts/pipeline.sh
```

### 분석 노트북
```bash
jupyter notebook notebooks/analysis.ipynb
```

---

## 참고

- [GATK Best Practices — Somatic SNV/Indel](https://gatk.broadinstitute.org/hc/en-us/articles/360035894731)
- [TCGA-BRCA (GDC)](https://portal.gdc.cancer.gov/projects/TCGA-BRCA)
- [HCC1395 cell line (SRA)](https://www.ncbi.nlm.nih.gov/sra)
