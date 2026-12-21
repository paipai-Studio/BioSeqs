# BioSeqs - MoonBit 生物信息学库

> GitHub: https://github.com/paipai-Studio/BioSeqs
>
> GitLink: https://gitlink.org.cn/IvanAXu/BioSeqs
>
> Mooncakes: https://mooncakes.io/docs/IvanAXu/BioSeqs

## 项目概述

BioSeqs 是一个基于 **MoonBit** 语言开发的生物信息学工具库，复刻主流生物信息学库（Biopython、Bioconductor、scikit-bio、Scanpy、scikit-allel、SeqKit、DendroPy、gffutils 等）的核心功能，并实现高效的序列组装算法。项目当前版本：`0.1.16`。

## 目录

- [Biopython 系列功能](#biopython-系列功能)
- [Bioconductor 系列功能](#bioconductor-系列功能)
- [分子动力学与结构分析](#分子动力学与结构分析)
- [已知精度降级与限制](#已知精度降级与限制)
- [Others 其他功能与算法](#others-其他功能与算法)
- [序列组装算法](#序列组装算法)
- [架构设计](#架构设计)
- [构建与测试](#构建与测试)

---

## Biopython 系列功能

### 序列处理与基础工具

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **Seq / MutableSeq** | `Bio.Seq` | 序列对象、可变序列编辑、互补、转录、翻译、环状 DNA 操作 |
| **SeqRecord** | `Bio.SeqRecord` | 带注释的序列记录（ID/description/annotations/features） |
| **SeqFeature** | `Bio.SeqFeature` | 序列特征与位置系统（Exact/Before/After/OneOf/Within）、SimpleLocation/CompoundLocation、链方向、LocationParser 位点字符串解析、扩展修饰符 |
| **SeqReference** | `Bio.Reference` / `Bio.Medline` | 文献引用管理、Medline/PubMed 解析、APA 格式化 |
| **Bio.Alphabet** | `Bio.Alphabet` | IUPAC DNA/RNA/蛋白质字母表、简化字母表、空位字母表 |
| **Bio.Data** | `Bio.Data` | IUPAC 数据、氨基酸映射、密码子表、互补碱基表 |
| **SeqUtils** | `Bio.SeqUtils` | GC 含量（gc_fraction 支持 remove/ignore/weighted 三种歧义碱基模式）、GC/AT 滑动窗口偏斜、GC123 密码子位置 GC、nt_search IUPAC 模糊序列搜索、six_frame_translations 六框翻译与 GC 可视化、seq3/seq1 三字母与单字母转换（IUPAC 扩展码 + custom_map/undef_code）、分子量、Tm 值（Wallace/盐校正）、ORF 预测、序列相似度、Hamming/Levenshtein 距离、CheckSum（GCG/SEGUID） |
| **SeqUtils 高级** | `Bio.SeqUtils` / `Bio.SeqUtils.ProtParam` / `MolWt` / `MeltingTemp` | 蛋白质参数（不稳定指数/GRAVY 28 种 scale/等电点/信号肽/二级结构倾向、Vihinen 柔性 `flexibility`、`protein_scale` 滑窗剖面、helix/turn/sheet 分数、280nm 摩尔消光系数）、分子量/消光系数/吸光度、Chou-Fasman 二级结构、IUPred 无序区、COILS 卷曲螺旋、Kolaskar 抗原性、Emini 可及性、Karplus-Schulz 柔性、ProtDao 无序预测、CircSeq 环状 DNA 酶切、**MeltingTemp 完整解链温度**（Tm_Wallace 经验法则、Tm_GC 八套经验公式、Tm_NN 近邻热力学 8 套 DNA/RNA/杂交参数表、盐校正方法 1-7 含 Mg2+/dNTP/Tris、错配与悬挂末端、自互补双链、DMSO/甲酰胺化学校正、自定义热力学表）、**独立等电点模块**（pKa 表 + 二分搜索净电荷零点，支持自定义 pKa 表） |
| **FreqAnalysis** | `Bio.FreqAnalysis` / `Bio.SeqUtils` | k-mer 计数、密码子使用频率、Shannon 熵、Wooton-Federhen 局部组成复杂度 (LCC)、语言学复杂度、DUST、CGR 混沌游戏表示、序列签名 |
| **CodonUsage** | `Bio.SeqUtils.CodonUsage` / `Bio.codonalign` / `Bio.SeqUtils` | **CodonUtils 密码子分析套件**：**NCBI 27 个密码子表**（表 1-6/9-16/21-33，Biopython 1.88 权威值，含表 6 Ciliate Nuclear TAA/TAG=Q、表 12 Alt Yeast CTG=S、表 22 Scenedesmus TCA=* 独特终止、表 25 SR1 TGA=G、表 26 Pachysolen CTG=A、表 29 Mesodinium TAA/TAG=Y、表 31 Blastocrithidia TGA=W、表 32 Balanophoraceae Plastid TAG=W、表 33 Cephalodiscidae Mitochondrial）、表元数据（名称/终止密码子/起始密码子）、反向表查询（AA→密码子列表）、GC123 密码子三位点 GC 含量、六框翻译（`seq_six_frame_translations` 支持 27 种密码子表）、**CAI 密码子适应指数**（Sharp & Li 1987，`cai_weights` + `codon_adaptation_index`）、**Nc 有效密码子数**（Wright 1990 精确 20-AA 算法，`seq_enc_wright`）、RSCU、GC3 偏斜、CBI/Fop、最优/稀有密码子检测 |
| **Kmer** | `Bio.Kmer` | k-mer 计数与频率分析、Jaccard 相似度、Hamming 距离、k-mer 谱 |
| **ApproxMatch** | `Bio.Seq.Approximate` | 近似字符串匹配（Levenshtein、错配/插入/缺失检测） |

### 序列 I/O 格式

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **SeqIO 统一接口** | `Bio.SeqIO` | seqio_parse / seqio_write / seqio_convert / seqio_read / seqio_to_dict |
| **SeqIO 索引随机访问** | `Bio.SeqIO.index` | seqio_index 一次性扫描字节偏移构建 SeqIndex（fasta/fastq/fastq-illumina/fastq-solexa/genbank/embl/tab）、keys/length/contains、get_raw 返回原始记录切片、get 按需解析单条 SeqRecord，按 ID 随机访问无需全量解析 |
| **FASTA / FASTQ / QUAL** | `Bio.SeqIO.FastaIO` / `QualityIO` | FASTA/FASTQ 解析与写入、质量编码处理、低级流式解析器（SimpleFastaParser / FastqGeneralIterator / 双行紧凑格式）、seqio_error_with_line 行号错误；QUAL 格式解析与写入（parse_qual / write_qual）、FASTQ 变体编码（fastq-illumina/ASCII 偏移 64、fastq-solexa/Solexa 编码）、质量分数转换（Phred ↔ Solexa）、PairedFastaQualIterator FASTA+QUAL 配对读取 |
| **pyfaidx 序列工具** | pyfaidx | FASTA 随机访问（`.fai`）之上的序列级工具：IUPAC 补码/反向/反向互补（含全模糊碱基表与非法字符报错）、GC 含量（gc / gc_strict / gc_iupac 加权）、wrap_sequence 定宽换行、BED/UCSC 区域串解析（bed_split / ucsc_split） |
| **pyfaidx 序列切片** | pyfaidx | pyfaidx `Sequence` 对象模型：`pyfaidx_slice_indices`（Python `slice.indices` 语义，含负索引/负步长/-1 哨兵）、切片/整数索引（1-based 与 0-based 坐标跟踪）、reverse/complement/reverse_complement、`fancy_name`、`orientation` |
| **pyfaidx 拼接** | pyfaidx | `Fasta.get_spliced_seq`：多区间（1-based、end 含端，超长 clamp）拼接；`rc=True` 时反转区间顺序并逐段反向互补 |
| **GenBank / EMBL** | `Bio.SeqIO.GenBankIO` / `EmblIO` | GenBank/EMBL 严格解析与写入（LOCUS/FEATURES/ORIGIN、ID/AC/DE/SQ） |
| **PIR / Tab** | `Bio.SeqIO.PdbIO (PIR/NBRF)` / `TabIO` | PIR/NBRF 蛋白/核酸格式、Tab 分隔（ID+序列） |
| **InsdcIO** | `Bio.SeqIO.InsdcIO` | INSDC 国际核苷酸序列数据库协作格式 |
| **UniProt XML** | `Bio.SeqIO.UniprotIO` | UniProt XML 解析、蛋白质条目、基因名、物种、功能注释、交叉引用 |
| **SwissProt** | `Bio.SwissProt` | Swiss-Prot/UniProt 平面文本解析、特征注释、参考文献、关键词 |
| **SeqXml** | `Bio.SeqIO.SeqXmlIO` | SeqXML 序列交换格式、XML 解析/序列化、DNA/RNA/Protein 类型、SeqRecord 互转 |
| **2bit / Nib** | `Bio.SeqIO.TwoBitIO` / `NibIO` | 2 位碱基编码、N 块/掩码块、小/大端序列化、子序列提取、反向互补 |
| **GFA** | `Bio.SeqIO.GfaIO` | GFA 基因组组装图：Segment/Link/Containment/Path、标签系统（Z/i/f）、图序列化、SeqRecord 转换 |
| **XDNA / GCK** | `Bio.SeqIO.XdnaIO` / `GckIO` | Geneious XDNA 2 位编码大端序、GCK_FILE 魔数、特征/序列/拓扑解析、校验和 |
| **IMGT / IgIO** | `Bio.SeqIO.ImgtIO` / `IgIO` | IMGT 免疫序列 13 字段管道分隔头部、IntelliGenetics/MASE 注释行、HLA 等位基因解析 |
| **SFF** | `Bio.SeqIO.SffIO` | SFF 454/Roche 流图二进制格式、编码/解码、质量修剪、按名称查找 |
| **SnapGene** | `Bio.SeqIO.SnapGeneIO` | SnapGene .dna 数据包结构（Comments/Features/Sequence/Primers/Notes）、JSON/XML 解析 |
| **ABI / Phd** | `Bio.SeqIO.AbiIO` / `Bio.Sequencing.Phd` | ABI Sanger 测序 trace（ABIF 二进制、4 通道）、Phred 碱基识别（BEGIN_SEQUENCE/碱基-质量-峰位） |
| **ACE** | `Bio.Sequencing.Ace` | ACE contig 组装格式：reads/contigs 解析、共有序列、覆盖度、GC 含量 |
| **Smart 结构域** | `Bio.Smart` | SMART 蛋白质结构域数据库解析、SMART/Pfam/SignalP/Transmembrane 分类、E 值过滤、GO 注释 |
| **ExPASy** | `Bio.ExPASy` | Swiss-Prot 条目解析、酶数据库查询、蛋白质参数计算、Cellosaurus 细胞系数据库平面文本解析 |
| **ExPASy ScanProsite** | `Bio.ExPASy.ScanProsite` | ScanProsite Web 服务：查询 URL 构造（seq/sig/db 等参数、`urllib.parse.urlencode` 的 quote_plus 编码、仅支持 output=xml）、`<scanprosite_response>` XML 解析为 Record（n_match/n_seq + matches 列表：sequence_ac/id/db、signature_ac、start/stop、level/level_tag，未知元素入 extras）、可注入 fetch 传输 |
| **ExPASy Prodoc** | `Bio.ExPASy.Prodoc` | prosite.doc 记录解析：`{PDOC}` accession、`{PS; NAME}` PROSITE 交叉引用、`{BEGIN}`/`{END}` 文本体、`[ 1]`/`[E1]` 文献与电子引用、多行作者续行与引文续行、`+----` 版权块跳过；prodoc_read（严格单记录）/ prodoc_parse（多记录迭代） |
| **UniGene** | `Bio.UniGene` | NCBI UniGene 固定宽度记录、序列/蛋白相似性/STS/转录本映射、SCOUNT 校验 |
| **GOA** | `Bio.UniProt.GOA` | GAF 2.2 基因本体注释 17 列格式、按 GO ID/aspect/evidence/taxon 过滤、序列化往返 |
| **GEO SOFT** | `Bio.Geo` | ^PLATFORM/^SAMPLE/^SERIES 实体、!属性行、#列定义、数据表、按类型/编号查询 |
| **KEGG** | `Bio.KEGG` | KEGG 基因/通路/化合物/酶记录解析、通路分析、KGML pathway XML 解析与序列化 |
| **KEGG REST** | `Bio.KEGG.REST` | REST 风格 KEGG API 客户端：kegg_info/list/find/get/conv/link 六种操作与对应 URL 构造器、多条目 "+" 分隔、化学式/exact_mass/mol_weight 检索选项、可注入 fetch 传输与 now 时钟、内置限速（每秒 3 次查询） |
| **SCOP** | `Bio.SCOP` | cla/des/hie 三文件 SCOP 层级（root→class→fold→superfamily→family→protein→species→domain）、PDB 残基片段、SCCS 比较 |
| **SCOP Raf / Dom** | `Bio.SCOP.Raf` / `Bio.SCOP.Dom` | ASTRAL RAF 序列图（0.01/0.02 版本头校验、7 列残基字段、3↔1 氨基酸映射 normalize_letters）、seqmap 解析/索引/index/slice/add/extend、scop_parse_residues 链与残基定义、RAF 域切割 get_seqmap、PDB ATOM/HETATM 残基级提取 get_atoms；SCOP Dom 废弃域文件制表符记录解析（sid/pdbid/fragments/hierarchy）、to_string 往返 |
| **CAPS** | `Bio.CAPS` | 酶切扩增多态性序列标记：差异酶切位点检测、内切酶切/阻遏分类、多酶并行扫描 |
| **GFF** | `Bio.GFF` | GFF3 格式解析、GFFFeature/GFFRecord、属性处理、特征提取 |
| **FSSP** | `Bio.FSSP` | FSSP 结构比对数据库：HEADER/TITLE/COMPND、ALIGNMENTS、Z-score/RMSD/PID |

### 序列比对

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **PairwiseAligner** | `Bio.Align.PairwiseAligner` | Needleman-Wunsch 全局 / Smith-Waterman 局部统一比对、Gotoh 仿射空位罚分（open+extend）、独立 target/query gap 参数、DNA/蛋白质 BLOSUM62 打分、identity%/gaps 计数、target/query 定位 |
| **Pairwise2** | `Bio.Pairwise2` | 灵活双序列比对、自定义打分函数 |
| **NW / SW 独立实现** | `Bio.Align.PairwiseAligner` | Needleman-Wunsch / Smith-Waterman 动态规划、回溯矩阵、自定义打分 |
| **AlignClusterer** | `Bio.Align.AlignClusterer` | 渐进式多序列比对（ClustalW 算法）、UPGMA 向导树、profile-profile 比对 |
| **Substitution Matrices** | `Bio.SubsMat` / `Bio.Align.substitution_matrices` | BLOSUM62/45、PAM250/30、ArrayData/SubsMatrix 基础设施、矩阵注册表、频率矩阵、log-odds 打分、Shannon 熵、KL 散度、NCBI 矩阵解析；内置 30 个 Biopython 1.88 权威替换矩阵（BLOSUM45/50/62/80/90、PAM30/70/250、DAYHOFF/JONES/GONNET1992、NUC.4.4/MEGABLAST/BLASTN、HOXD70/TRANS、BLASTP、SCHNEIDER 密码子矩阵等） |
| **MultipleSeqAlignment** | `Bio.Align` | 多序列比对对象与操作 |
| **AlignInfo / AlignAbstract** | `Bio.Align.AlignInfo` / `AlignAbstract` | 一致性序列、保守位点、Shannon 熵、成对序列同一性、简约信息位点、同一性矩阵 |
| **CodonAlign** | `Bio.codonalign` | 密码子替换分类、dN/dS Nei-Gojobori、Z-test 选择检验、Fisher 中性检验、滑窗 dN/dS、BH-FDR、成对 Ka/Ks 表 |
| **AlignIO** | `Bio.AlignIO` | 比对文件 I/O（ClustalW/FASTA/Stockholm/PHYLIP） |
| **Clustal 现代 API** | `Bio.Align.clustal` | Clustal metadata 与 interleaved block 严格读写、累计残基数、consensus、坐标路径、跨行投影、统计、canonical 写回 |
| **PHYLIP 现代 API** | `Bio.Align.phylip` | sequential/interleaved 自动识别、固定宽度名称、坐标统计、canonical writer |
| **共享参考比对合并** | `Bio.Align.Alignment.from_alignments_with_same_reference` | 混合 PWA/MSA 输入、首端/内部/末端 insertion 同步、多 query 投影、局部坐标与 metadata 保留 |
| **Alignment 坐标组合** | `Bio.Align.Alignment.map/mapall` | alignment path 组合、local clipping、gap/正反链传播、双向坐标查询、PSL、1:1/1:3 codon-aware MSA 投影 |
| **Alignment 详细计数评分** | `Bio.Align.Alignment.counts` | 左/内部/右 insertion/deletion、gap open/extend、identity/mismatch/positive、wildcard、替换矩阵与十二类 affine gap 总分 |
| **Alignment 频率与替换统计** | `Bio.Align.MultipleSeqAlignment.substitutions` / `Alignment.frequencies` | 每列字母加权计数（`'-'` gap 行）、列归一化频率、全比对背景频率、对称残基替换计数矩阵（序列权重、M=(M+Mᵀ)/2）、观测对频率 q_ij、BLOSUM 式背景 p_i、q_ij/e_ij 相对频率（log-odds 替换矩阵估计） |
| **PSL / PSLX** | `Bio.Align.psl` | 21/23 列严格读写、核酸与 translated DNA-protein 3:1 路径、正反链坐标、block/gap 统计、sequence-aware recount、坐标映射 |
| **SAM 感知比对** | `Bio.Align.sam` | SAM header 与 typed tag 严格读写、显式 CIGAR path、soft/hard clipping、反向链序列与 PHRED、MD/NM 坐标映射 |
| **A2M 状态感知 MSA** | `Bio.Align.a2m` | match/insertion 列状态、大小写与点语义、严格读写、坐标映射、插入槽、pair counts、共识与 match-only 投影 |
| **EMBOSS 输出** | `Bio.Align.emboss` | srspair/pair/simple 报告、多 alignment 与多序列、局部/反向坐标、consensus 统计、compact path、canonical 往返 |
| **Exonerate 输出** | `Bio.Align.exonerate` | cigar/vulgar 严格读写、完整 M/5/I/3/C/G/N/S/F 操作路径、正反链与 protein strand、3:1 translated 坐标、双向映射 |
| **GCG MSF** | `Bio.Align.msf` | AA/NA/PileUp 严格解析、interleaved rows、标准 GCG checksum、gap 规范化、坐标路径、统计、canonical writer |
| **NEXUS** | `Bio.Align.nexus` | DATA/CHARACTERS/TAXA block、nested comments、quoted taxa、sequential/interleaved MATRIX、MATCHCHAR、坐标统计 |
| **Stockholm** | `Bio.Align.stockholm` | 多记录严格读写、GF/GS/GR/GC、reference/database reference、insertion/deletion 列、all-gap 压缩、坐标统计 |
| **UCSC Chain** | `Bio.Align.chain` | 12/13 字段严格读写、连续多记录、正反 target/query 绝对坐标路径、size/dt/dq 块、双向位置/区间映射、反转 |
| **MAF / index** | `Bio.Align.maf` | MAF track/header 与 a/s/i/e/q 严格读写、正负链绝对坐标、任意 component 映射、MafIndex 半开查询、多外显子拼接 |
| **Mauve XMFA** | `Bio.Align.mauve` | `#SequenceN*` metadata、LCB、正负链坐标、区间索引、跨序列投影、统计、序列重建 |
| **BED pairwise** | `Bio.Align.bed` | BED3-BED12 严格读写、正负链 target/query 路径、exon block 重建、双向 residue 映射、半开区间查询、分级 writer |
| **BigBed / BigMaf / BigPsl** | `Bio.Align.bigbed` / `bigmaf` / `bigpsl` | BigBed v4 二进制、AutoSQL 扩展、多级 B+ tree/R-tree、zlib DEFLATE、区间/名称查询、bedMaf/bedPsl 语义 |
| **BigWig** | `rtracklayer BigWigFile`（`export.bw`/`import`/`summary`） | BigWig v3/v4 二进制（magic 0x888FFC26）、bedGraph/variableStep/fixedStep 三种段、B+ tree 染色体表、R-tree 索引、zoom 汇总层、zlib 段、intervals/values(NaN 填充)/stats 六统计量（mean/min/max/cov/sum/样本 std，累积 floor 分箱）、writer 全量校验 |
| **Tabular 搜索轨迹** | `Bio.Align.tabular` | BLAST outfmt 7、FASTA 8CB/8CC、BTOP/aln_code traceback、链向与 translated 坐标 |
| **POA 图比对** | POA (Lee et al. 2002) / abPOA 风格 | `poa.mbt`：偏序图多序列比对（`poa_new`/`poa_add` 逐条并入 DAG、相同字符并点权重+1、天然表达 indel/重组分支结构）、`poa_consensus` 拓扑列多数投票共识、`poa_msa` 图列对齐行，适合多样本共识与长读长纠错 |
| **mmseqs2 本地蛋白搜索** | mmseqs2 / linclust（筛查级） | `mmseqs.mbt`：prefilter→align 两段式流水线（k-mer 倒排索引种子检索 + 对角线合并 + ungapped x-drop 延伸预筛 → Smith-Waterman 精化 + Karlin-Altschul E-value 排序）、linclust 风格共享 k-mer 贪心预聚类 |

### 搜索结果解析

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **BLAST 基础** | `Bio.Blast` (legacy) | 历史 tabular/XML 标签解析、HSP 过滤与最佳匹配 |
| **现代 BLAST XML** | `Bio.Blast` | XML1/XML2 严格解析与规范写回、多 query/report、parameters/statistics、description/taxonomy、八类 BLAST 程序的链向/translated HSP 坐标路径 |
| **BLAST Applications** | `Bio.Blast.Applications` | 8 种 BLAST 变体命令行包装、快速构建器、参数管理、命令构建与验证 |
| **NCBI WWW qblast** | `Bio.Blast.NCBIWWW` | qblast_put_url 提交 URL 构造（blastn/blastp/blastx/tblastn/tblastx、megablast、expect/hitlist_size/entrez_query/descriptions/alignments/matrix_name/gap_costs/word_size/threshold/nucl_reward/penalty/ncbi_gi 全套参数、qblast_quote URL 编码）、PUT 响应 RID/RTOE 解析（qblast_parse_put）、SearchInfo 状态轮询（WAITING/READY/FAILED/UNKNOWN，qblast_parse_status）、结果下载 URL 构造、NcbiBlastClient 可注入 fetch/now 传输与 1/3 秒限速、submit/check_status/fetch_result/qblast 完整工作流 |
| **SearchIO 统一模型** | `Bio.SearchIO` | QueryResult / Hit / HSP / Fragment 四层结构、E-value 过滤、BLAST 转换 |
| **HMMER3** | `Bio.SearchIO` (HmmerIO) | domtblout 域表、文本格式、domain 聚合、非 verbose 文本与 --noali |
| **Infernal** | `Bio.SearchIO.InfernalIO` | cmscan/cmsearch tabular 1/2/3 自动检测、CM/HMM-only、正负链坐标、local-end 多片段 |
| **BLAT PSL / PSLX** | `Bio.SearchIO.BlatIO` (`blat-psl`) | 21/23 列严格解析与写回（列数校验）、psLayout header 跳过、负链 block 坐标重定向、蛋白 query 自动检测（hit block 3:1 跨度）、UCSC millibad identity 与 score、QueryResult/Hit/HSP 连续分组与同名 hit 合并、PSLX block 序列、psLayout header 写出、SearchIO 通用模型转换（0-based→1-based） |
| **FASTA 搜索** | `Bio.SearchIO.FastaIO` | -m8 紧凑表格、-m9 注释头、元数据提取 |
| **HH-suite HHR** | `Bio.Align.hhr` | HHsearch/HHblits HHR 严格解析、profile-profile 比对、consensus/二级结构/DSSP/confidence 注释、命中筛选、坐标映射、序列化往返 |
| **Exonerate vulgar/cigar** | `Bio.SearchIO.ExonerateIO` | vulgar 比对块三元组、cigar 格式、格式自动检测、分数过滤、内含子统计、字符串重建 |
| **Exonerate C4 文本** | `Bio.SearchIO.ExonerateIO.exonerate_text` | C4 层次 Document/Query/Hit/HSP/Fragment、3/4/5 行模型、wrapped blocks、intron/NER/split codon/frameshift、翻译与坐标投影 |
| **InterProScan** | `Bio.SearchIO.InterproscanIO` | TSV 14 列格式解析（蛋白 ID/数据库/签名/位置/分数/IPR/GO）、按数据库/蛋白过滤、GO 条目提取、按蛋白分组 |
| **COMPASS** | `Bio.Compass` | COMPASS profile-profile 比对输出、多记录解析（SW 分数/E 值/百分比一致性/比对序列）、过滤与摘要 |

### 系统发育树

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **Phylo 基础** | `Bio.Phylo` | 树结构（Clade/Tree）、距离计算、可视化 |
| **TreeIO** | `Bio.TreeIO` | Newick / NHX 格式解析与序列化、树操作、修剪 |
| **TreeConstruction** | `Bio.Phylo.TreeConstruction` | `DistanceCalculator` 全 31 模型（identity、blastn→NUC.4.4、BLOSUM/PAM/DAYHOFF 等 30 个替换矩阵、skip_letters 空位/终止符规则、Bad letter 错误、可 >1 的 IUPAC 距离）、距离矩阵建树 UPGMA/WPGMA/NJ、Jukes-Cantor/Kimura 校正模型（MoonBit 扩展） |
| **PhyloXML** | `Bio.Phylo.PhyloXML` | PhyloXML 格式解析/序列化、Newick 双向转换、分类单元注释 |
| **NeXML** | `Bio.Phylo.NeXML` | NeXML 格式解析与序列化、OTUs/Trees/Characters 数据模型、Newick 转换 |
| **CDAO** | `Bio.Phylo.CDAO` | CDAO 本体 RDF/XML 格式、Tree/Node/TU/Edge 三元组建模、Newick 双向转换、命名空间处理 |
| **Parsimony** | `Bio.Phylo.Parsimony` | Fitch 算法（状态集交集/并集）、Sankoff 算法（动态规划+代价矩阵） |
| **Parsimony Tree Construction** | `Bio.Phylo.TreeConstruction` | `ParsimonyScorer`（Fitch/Sankoff、无根树自动中点定根）、`NNITreeSearcher` NNI 爬山搜索、`ParsimonyTreeConstructor`（默认 identity-UPGMA 起始树，Biopython 等权平均/平局取后规则）、`Tree.root_at_midpoint` 中点定根 |
| **Consensus** | `Bio.Phylo.Consensus` | 多数规则（含 cutoff）/严格/Adam 一致性树、clade 支持度标注 `get_support`、非参数 bootstrap（列重采样索引、NJ 重复树、`bootstrap_consensus` 一站式）、共识树 Newick 序列化 |
| **Phylo Metrics** | `Bio.Phylo` (metrics) | Colless 平衡指数、Robinson-Foulds 距离、距离矩阵 |
| **Trie** | `Bio.Phylo.Trie` | 前缀树数据结构、插入/查找/前缀匹配/最长前缀/子串搜索、限制酶位点检测、引物匹配 |
| **PopGen 基础** | `Bio.PopGen` | 等位基因频率、FST、哈迪-温伯格检验 |
| **PopGen 高级** | `Bio.PopGen` (advanced) | Tajima's D、Fu & Li's D/F、McDonald-Kreitman 检验、等位基因频率谱、中性综合分析 |
| **GenePop** | `Bio.PopGen.GenePop` | GenePop 基因型解析、等位基因频率、杂合度、序列化往返 |
| **Align.analysis** | `Bio.Align.analysis` | dn/ds Nei-Gojobori、进化距离 Jukes-Cantor/Kimura、选择压力分析 |
| **PAML 兼容层** | BioSeqs API | Nei-Gojobori 风格 dN/dS、Jukes-Cantor 校正、密码子使用分析（不解析 PAML 控制文件） |
| **PAML codeml** | `Bio.Phylo.PAML.codeml` | 严格 control 读写、CODONML/AAML、多 NSsites/branch-site/clade/free-ratio、pairwise、距离矩阵、BEB/NEB、AIC/BIC/LRT |
| **PAML baseml** | `Bio.Phylo.PAML.baseml` | 严格 control 读写、JC69 至 UNRESTu、参数/SE、kappa、REV/UNREST Q 矩阵、rate-class、auto-dGamma、nhomo 节点、AIC/BIC/LRT |
| **PAML yn00** | `Bio.Phylo.PAML.yn00` | 严格 control 读写、NG86/YN00/LWL85/LWL85m/LPB93、PAML 4.1-4.9i 兼容、对称矩阵与统计汇总 |
| **Phylo Applications** | `Bio.Phylo.Applications` / `Bio.Phylo.Applications._Fasttree` | 系统发育命令行包装：FastTree（-nt/-n/-quote 核苷酸、-boot 支持度、-gtr/-gamma/-spr/-mlnni/-wag/-pseudo）、PhyML（-d 数据类型、-m 替换模型、-b bootstrap、-c/-a/-s SPR、-o tlr、--rand_start/--n_rand_starts/--r_seed）、RAxML（-s/-n/-m 分区模型、-f a 快速 bootstrap、-x/-N 重采样、-q 分区、-t/-r/-g 起始/约束树、-T 线程、-o 外群、-w 工作目录） |
| **treeio** | treeio | 系统发育树 I/O 统一框架：Newick 解析/序列化往返、Beast/MrBayes `&` 注释解析、jplace（placements+fields）、r8s 多树、phylip 顺序格式、树统计（节点/叶/内部计数）、二叉/有根检查、总枝长与最大深度 |
| **tidytree** | tidytree | 系统发育树 tidy 操作：as_tibble 行式表达、offspring/child/parent/sibling/MRCA 拓扑查询、ancestors/tips/internal 节点过滤、node_depth/branch_length/dist_to_root/patristic_distance 距离、post_order/pre_order 遍历、filter_tips/filter_internal/select 子集、print 表格输出 |
| **TreeTime-lite 分子钟** | TreeTime | 分子钟标定与祖先序列重建：root-to-tip 最小二乘回归（替换速率/根日期/R²/逐叶残差）、时间树节点日期推算、Jukes-Cantor + Felsenstein 剪枝逐位点边际后验、节点共识序列与置信度、JSON 输出 |

### PDB 结构分析

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **PDB 数据类型** | `Bio.PDB` | 原子/残基/链/模型解析、结构操作 |
| **PDB 结构 I/O** | `Bio.PDB.PDBParser` / `MMCIFParser` | PDB 文件 I/O、mmCIF 数据块/类别/原子位点提取 |
| **mmCIF writer** | `Bio.PDB.mmcifio` | Structure 对象序列化、data block/header/atom_site loop 20 列格式化、HETATM 支持、round-trip 验证 |
| **MMCIF2Dict** | `Bio.PDB.MMCIF2Dict` | mmCIF 原始 tokenizer → 扁平 `{token: [values]}`：单/双引号字符串、`;` 多行块、`#` 注释、`loop_` 列展开、`data_` 块标记 |
| **BinaryCIF** | `Bio.PDB.binary_cif` | 纯 MoonBit MessagePack 解析、ByteArray/FixedPoint/IntervalQuantization/RunLength/Delta/IntegerPacking/StringArray 七类逆编码、三态缺失值、Structure 转换 |
| **MMTF** | `Bio.PDB.mmtf` | MMTF 二进制、IEEE 754 浮点、MsgPack 风格整数、Run-length/Delta/Recursive 编码、层级结构、键/实体/晶体学 |
| **NACCESS** | `Bio.PDB.NACCESS` | NACCESS .rsa/.asa 解析、残基/原子级 ASA、绝对/相对/侧链/主链、链总和、Structure 互转 |
| **DSSP** | `Bio.PDB.DSSP` | 二级结构预测、溶剂可及表面积 SASA、Ramachandran 图、结构质量评估 |
| **SASA** | `Bio.PDB.SASA` | Shrake-Rupley 滚动球（Fibonacci 球面采样）、范德华半径查表、逐原子/残基/链 SASA、骨架/侧链拆分 |
| **HSExposure** | `Bio.PDB.HSExposure` | 蛋白质残基半球暴露度计算 |
| **Packing** | `Bio.PDB.Packing` | 局部包装密度、SASA Lee-Richards、范德华半径、低包装区域识别、球体点生成 |
| **Dice + Selection** | `Bio.PDB.Dice` | PDB 结构切割（链/残基/原子/模型提取）、B 因子/occupancy 过滤、几何选择、结构统计、序列提取 |
| **PDBList** | `Bio.PDB.PDBList` | PDB 结构下载管理、文件路径生成、过期 PDB 解析 |
| **alphafold_db** | `Bio.PDB.alphafold_db` | AlphaFold 结构预测数据库客户端：预测列表 URL 构造（`/api/prediction/{accession}`）、预测 JSON 解析（entryId/cifUrl/pdbUrl/pdbId/uniprot 区间/版本）、mmCIF 文件名提取、可注入 fetch 传输 |
| **alphafold_esm** | `Bio.PDB.alphafold_db` / biotite.database.afdb / ESMFold | **AlphaFold/ESMFold 预测结构集成**（原生 Biotite 缺失）：AFDB 文件服务模型拉取（`AF-{acc}-F{frag}-model_v{v}.pdb/.cif` URL 构造 + 可注入 fetch）、pLDDT 解析（B 因子列/`B_iso_or_equiv`，CA 踪迹）、AFDB 四档置信度分档（very high/confident/low/very low）与官方四色色板（#0053D6/#65CBF3/#FFDB13/#FF7D45）、pLDDT 摘要（均值+四档占比文本）与首个低置信残基定位、**PAE 矩阵解析**（裸矩阵 / AlphaFold result JSON `predicted_aligned_error`+`max_predicted_aligned_error` / ESMFold `pae` / AFDB `pae_matrix` 四种 JSON 形态，以及 mmCIF `_ma_qa_metric.local_pairwise_atom_pair` 循环文本扫描器与数据块解析）、逐位最大 PAE 与矩阵最大值、模型解析（PDB TITLE/mmCIF `_struct.title` 元数据 → AtomArray+pLDDT+PAE）、ESMFold/ESM Metagenomic Atlas 折叠 API 客户端（POST FASTA 序列→PDB 文本、端点可替换、400 残基与大小写校验）、**置信度着色 SVG 渲染**（pLDDT CA 投影官方四色+图例占比、PAE 蓝白黄热图+色条） |
| **PDBMLParser** | `Bio.PDB.PDBMLParser` | PDBML(PDB XML) 结构解析：命名空间感知 XML 解析、头元数据（title/keywords/idcode/沉积日期/方法/分辨率）、残基 ID 解析（HETATM→H/W）、Model→Chain→Residue→Atom 层级构建（0 基 model ID） |
| **ParsePDBHeader** | `Bio.PDB.ParsePDBHeader` | PDB 头部元数据解析（HEADER/TITLE/COMPOUND/SOURCE/REMARK/AUTH/DBREF） |
| **SVDSuperimposer** | `Bio.PDB.SVDSuperimposer` | SVD 蛋白质结构叠合、旋转矩阵、平移向量、RMSD |
| **QCPSuperimposer** | `Bio.PDB.QCPSuperimposer` | 四元数特征多项式叠合、高精度旋转、RMSD |
| **QuaternionSuperimposer** | `Bio.PDB.Superimposer` | 四元数结构叠合（Coutsias N 矩阵 + Jacobi 特征分解求最大特征向量）、旋转矩阵/平移向量/RMSD、变换应用、正交性保证 |
| **msigdbr** | `Bioconductor msigdbr` | MSigDB 基因集库（Hallmark H / Curated canonical C2 / Ontology C5 内置目录）、GMT 读写往返、基因 ID 映射（symbol↔Entrez，未映射保留）、集合大小过滤、基因出现频率、集合 Jaccard 相似度，与 GSEABase `GmtGeneSet` 结构互通 |
| **ashr** | `Bioconductor ashr` | 自适应收缩（经验贝叶斯）：unimodal 正态混合先验 + EM 估计、后验均值/后验标准差、局部错误符号率 lfsr、收缩因子、z-score 便捷接口，用于 DESeq2/edgeR/limma 下游 logFC 稳定化 |
| **EBImage** | `Bioconductor EBImage` | 灰度影像处理：Otsu 阈值分割、高斯平滑、Sobel 边缘、腐蚀/膨胀/开闭运算（cross/square/disk 结构元素）、4/8 连通域标记、目标特征（面积/质心/外接框）、marker 分水岭分割、ASCII 可视化 |
| **CEAligner** | `Bio.PDB.cealign` | CA/C4' 引导原子、AFP 路径搜索、CE Z-score、QCP 刚体叠合、全原子变换 |
| **MAalign** | `Bio.PDB.MAalign` | 多蛋白质结构比对、Kabsch 算法迭代对齐、保守性分析 |
| **StructureAlignment** | `Bio.PDB.StructureAlignment` | 多结构比对、动态规划、RMSD/TM-score、渐进式多结构比对 |
| **结构聚类与检索 (TM-align)** | biotite.structure.compare / TM-align (Zhang & Skolnick 2005) | `structure_search.mbt`：结构相似性搜索与折叠聚类管道——**TM-align 迭代对应搜索**（三族种子：对角偏好 DP / gapless threading 双向全偏移 / 10 残基片段锚的 (i−j) 偏移假设聚合 top-k → 各自独立迭代：Kabsch 叠合 → 距离打分 s=1/(1+(d/d_cut)²) 的 NW 重对齐（4.5·d0 起每轮 ×0.85 收缩、下限 1.5·d0、gap 0.6）→ 多假设取双方向 TM 总和最优；片段锚假设使部分同源（共享片段+附加域）不被离群残基的 Kabsch 劫持拖入局部最优；输出双方向 TM-score（各自长度+d0 归一）/对齐 RMSD/残基映射/刚体变换/逐对距离）、**批量叠合与矩阵**（`tm_align_batch` refs×mobs 全对、`tm_similarity_matrix` 双向均值对称 TM 矩阵）、**折叠类型聚类**（`tm_fold_clusters` 距离 1−TM 的 average-linkage 阈值合并 → 簇 medoid 表征（簇内平均 TM 最高）+ mean_tm + labels）、**近邻检索**（`tm_neighbor_search` 以 query 归一 TM 降序 top-k，并列按库索引升序）、**AtomArray CA 级 API**（`ca_qpoints`/`tm_align_to`/矩阵/聚类/检索）、**SVG 三件套**（折叠聚类热图 蓝白红发散着色+簇块描边+色条、检索条形图+0.5 阈值虚线、对齐残基距离 profile+d0 参考线）；fixture 采样结构（α 螺旋/β 发夹 + 低频构象噪声与刚体扰动）；诚实声明：种子缺二级结构/序列同源（环置换/大重排命中率低于官方）、阈值调度与 gap 罚分为简化常数、高对称折叠的等价偏移解由多假设按 TM 裁决、筛查/教学级 |
| **ResidueDepth** | `Bio.PDB.ResidueDepth` | 残基深度、晶体学 B 因子、溶剂可及性、埋藏度 |
| **PSEA** | `Bio.PDB.PSEA` | 二级结构预测（CA-CA 距离、虚拟键角/二面角、H/E/C 三态→八态） |
| **FragmentMapper** | `Bio.PDB.FragmentMapper` | DSSP 二级结构分类 (H/E/S/L/T/C)、片段分配/合并/过滤、覆盖率 |
| **internal_coords** | `Bio.PDB.internal_coords` | 键长/键角/扭矩角 (phi/psi/omega/chi)、二面角计算、内部→笛卡儿转换、扩展链构建、旋转异构体库、Ramachandran 区域 |
| **ic_rebuild** | `Bio.PDB.ic_rebuild` | NeRF（Natural Extension Reference Frame）算法：内坐标→笛卡尔坐标重建、链重建、键长/键角/二面角提取、round-trip 验证 |
| **AbstractPropertyMap** | `Bio.PDB.AbstractPropertyMap` | 残基属性统一访问接口：按 (chain, resseq, icode) 索引、属性过滤、统计汇总、TSV 导出、多映射合并 |
| **Nexus Trees/Nodes** | `Bio.Nexus.Trees` / `Bio.Nexus.Nodes` | NEXUS TREES 块解析：TREE 行、TRANSLATE 表、多树集合、Newick 往返、patristic 距离、总枝长、叶节点查询 |
| **Vectors** | `Bio.PDB.vectors` | 3D Vector3、RotationMatrix3、叉积、Kabsch 叠合、二面角 |
| **chem_utils** | `Bio.PDB.chem_utils` | 范德华/共价半径、键长/键角/二面角、经验式/分子式量、氢键长度 |
| **PDB 结构分析高级** | `Bio.PDB` (advanced) | 主链二面角、氢键检测、二级结构分配、疏水性分析 |
| **Polypeptide** | `Bio.PDB.Polypeptide` | 氨基酸组成、疏水性、跨膜预测、等电点 |
| **protein_analysis** | `Bio.protein_analysis` | Kyte-Doolittle 疏水性、GOR 二级结构、Hopp-Woods 抗原性、跨膜区段、AA/二肽/三肽组成、Shannon 熵保守性评分 |
| **结构筛查管线** | SCOP 折叠类 + IUPred/COILS（筛查级） | `structure_screening.mbt`：Chou-Fasman 二级结构 → SCOP 一级折叠类规则判定（all-α/all-β/α-β/α+β/coil，按含量与 H/E 段交替模式）→ 无序区（IUPred）+ 卷曲螺旋（COILS）+ 溶解性警告全景报告（JSON/文本），衔接 dssp/tm_score/cealign 结构栈 |

### 模体、数据库接口与其它

| 功能模块 | 对应 Biopython | 核心功能 |
| :--- | :--- | :--- |
| **Motifs 基础** | `Bio.motifs` | PWM、MEME 格式、模体搜索、per-position 信息含量、总信息含量、序列 Logo、模体富集、Pearson 相关性比较 |
| **Motifs 高级** | `Bio.motifs` (advanced) | JASPAR PFM、TRANSFAC 格式、模体最优比对、KL/JS 散度、模体聚类 |
| **Motifs 阈值** | `Bio.motifs.thresholds` | PSSM 打分分布动态规划（motif/background 双密度网格）、threshold_fpr/fnr、balanced（FNR=FPR×rate）、patser（FPR=2^-IC）、标量 pseudocount 计数直建 |
| **AlignAce / MEME / MAST / Transfac** | `Bio.Motifs.*` | AlignAce PFM 解析、MEME PSPM/E 值/背景、MAST p 值/E 值、TRANSFAC PFM/AC/ID/DE/BF/CC、序列化往返 |
| **Motif Scan (FIMO)** | FIMO 风格 | PWM→PSSM log2 似然比、正反向互补扫描、动态规划 p 值卷积、匹配汇总 |
| **Motif Matrix** | `Bio.motifs.matrix` | PFM/PPM/PWM/PSSM 统一矩阵抽象、PFM→PPM→PWM→PSSM 转换管线、信息含量（bits）、log-odds 打分、序列扫描、反向互补 PWM、共识序列 |
| **Motif Discovery (de novo)** | MEME / AlignACE | de novo 模体发现（`motif_discovery.mbt`）：多起点 EM（OOPS/ZOOPS 语义、位点后验→加权 PWM 重估、双链搜索、伪计数平滑、似然收敛判定）+ Gibbs 采样（逐序列留一采样、确定性 RNG、多重启取最优 IC 解）、信息含量评分、consensus 与 per-site 定位打分、`DiscoveredMotif::to_motif` 与 `Bio.motifs` PWM/扫描/MEME 序列化栈闭环 |
| **ClusterBuster** | `Bio.motifs.clusterbuster` | ClusterBuster 聚类 motif 格式解析：>cluster 头、motif 名、概率 PFM 行、多簇/多 motif 序列化往返、与 MotifPFM 互转、簇评分 |
| **seqLogo** | Bioconductor seqLogo 风格 | PWM 构建、信息含量 IC、ASCII 艺术 logo 渲染、一致性序列、自定义背景频率 |
| **Prosite** | `Bio.Prosite` | Prosite 模体数据库搜索、模式解析、匹配算法、得分计算 |
| **Restriction** | `Bio.Restriction` | REBASE **1088 个酶**全量数据库（`restriction_db.mbt`）：IUPAC 简并位点、回文识别、单切/双切/未表征酶、线性/环状 search（切点 1-based，跨原点桥接）与 catalyse 片段、elucidate/frequency/端型（blunt/5'/3'/unknown）/供应商目录、compatible_overhang/compatible_ends 粘性端相容、isoschizomer/neoschizomer/equischizomer 同裂酶关系、RestrictionBatch 批量检索（add/remove/add_supplier/elements）、RestrictionAnalysis 全套过滤（with/without/n_sites、blunt、overhang5/3、defined、between/only_between/show_only_between、outside/only_outside、do_not_cut） |
| **Restriction PrintFormat** | `Bio.Restriction.PrintFormat` | 酶切结果三种排版：list（字母序列表）、number（按酶切次数分组）、map（正/反链图形化图谱，60 列分段 + 切点标注） |
| **ProtParam** | `Bio.SeqUtils.ProtParam` | 分子量、不稳定指数、GRAVY（28 种注册疏水性 scale 命名切换）、等电点、信号肽、二级结构倾向、Vihinen 柔性窗口 `flexibility`、任意氨基酸 scale 滑窗剖面 `protein_scale`（edge 线性权重）、helix/turn/sheet 残基分数 `secondary_structure_fraction`、280nm 摩尔消光系数 `molar_extinction_coefficient` |
| **Proteomics** | `Bio.SeqUtils.Proteomics` | 8 种蛋白酶切（胰酶/糜酶/胃酶/LysC/ArgC/CNBr/GluC/AspN）、同位素分布、b/y 碎片离子 |
| **Entrez** | `Bio.Entrez` | NCBI 数据库 ESearch/EFetch、PubMed/Gene/Taxonomy 解析 |
| **Entrez E-utilities** | `Bio.Entrez` | 全套 9 个 E-utility：EInfo（数据库列表/字段与链接名，20190110 DTD）、ESearch（Count/RetMax/RetStart/IdList/QueryTranslation/QueryKey/WebEnv 历史）、EFetch（rettype/retmode 原始记录与 history 拉取，≥200 ID 自动 POST）、EPost（WebEnv/QueryKey 会话）、ESummary（DocSum/Item 文档摘要）、ESpell（拼写建议与 Replaced 列表）、ELink（跨库 LinkSetDb/LinkName 关联）、EGQuery（全局跨库计数）、ECitMatch（引文字符串 bdata 检索 PMID）、entrez_quote_plus URL 编码、可注入 fetch/now 传输、内置限速（无 API key 每秒 3 次） |
| **Datastore** | BagIt 风格（Bio.Entrez 缓存思路） | MD5（RFC 1321 完整实现）内容寻址 bag：add/manifest-md5.txt/bagit.txt/bag-info.txt（Payload-Oxum）、fetch-through 缓存（hit/miss 统计）、verify 校验、外部清单 load_bag 加载、字典序 names/tags |
| **BiocFileCache** | BiocFileCache | 本地文件缓存管理：add/get/remove/clean、bfcrpath 路径解析、bfcquery 模糊搜索、bfcneedsupdate 远程 staleness 检测、etag 更新、标签管理、FNV-1a 内容校验、hit/miss 统计 |
| **Taxonomy** | `Bio.Taxonomy` | NCBI 分类数据库、分类树操作、谱系查询、共同祖先计算 |
| **Medline** | `Bio.Medline` | Medline/PubMed 记录解析、APA 引用、MeSH 过滤 |
| **mirna_targets** | `targetscan` 风格 / Biopython 思路 | microRNA 靶标预测：seed 区域提取（miRNA 2-8 位）、seed 类型（6mer/7mer-m8/7mer-A1/8mer）分类、3'UTR 扫描（正向+反向互补匹配，GU 摆动）、context++ 简化打分（seed 权重 + 局部 AU 富集 + 位置权重）、miRNA:mRNA 双向查询、靶位点 TSV 导出 |
| **orfik** | `ORFik` R/Bioconductor | ORFik 风格 ORF 精细化：六框 ORF 扫描（ATG + 可选起始密码子）、ORF 分类（5'UTR / CDS / 3'UTR / uORF / dORF / overlapping）、Kozak 共识打分（gccRccAUGG：-3 A/G +4 G 强权重）、长度过滤、ORF 序列提取与翻译验证、GFF 导出 |
| **xcms_peaks** | `xcms` R/Bioconductor | xcms 风格色谱峰检测：chromatogram 数据结构（rt + intensity）、基线估计（滚动最小值/分位数）、噪声估计（MAD）、centWave 简化版（连续高于阈值区域 + 高斯/抛物线拟合峰边界）、matchedFilter 简化版（移动平均滤波 + 局部极大值检测）、峰特征（mz/rt/rtmin/rtmax/面积/snr/fwhm）、ASCII 可视化 |
| **EMBOSS 工具** | EMBOSS suite | GC 偏斜、AT 偏斜、分子量、Tm、ORF 查找、距离计算、蛋白质参数 |
| **Primer3** | `Bio.Emboss.Primer3` | Wallace/盐校正 Tm、GC 含量、自互补/交叉二聚体评分、发夹 3' 端检测、正/反向候选流水线 |
| **PrimerSearch** | `Bio.Emboss.PrimerSearch` | EMBOSS primersearch 风格引物匹配：引物对文件解析、错配容忍搜索、PCR 产物推断（正/反向链）、产物大小过滤、EMBOSS 输出格式化 |
| **FreqTable** | `Bio.SubsMat.FreqTable` | 计数/频率字典、read_count/read_freq 文本解析、Shannon 熵、KL 散度、Jensen-Shannon 距离、归一化 |
| **Affy** | `Bio.Affy` | Affymetrix 芯片、RMA 标准化、背景校正、分位数归一化 |
| **Affy CelFile** | `Bio.Affy.CelFile` | Affymetrix CEL 文本格式（v3.x/v4 ASCII）解析：`[HEADER]`/`[INTENSITY]`/`[MASK]`/`[OUTLIERS]`/`[MODIFIED]` 段、DatHeader 网格解析、行优先 intensities/stdevs/npix 矩阵、probe-level 统计（mean/median/range/percentile/IQR/MAS5 background）、mask/outlier 比例 |
| **Graphics / GenomeDiagram** | `Bio.Graphics` / `Bio.Graphics.GenomeDiagram` | Track/Feature/Diagram 数据模型、Rectangle/Arrow/Diamond 形状、SVG 生成、自动标注 |
| **Chromosome** | `Bio.Graphics.Chromosome` | 染色体/特征/区域/带、SVG 线性/圆形渲染、G 带染色、核型图 |
| **DistributionPlot** | `Bio.Graphics.DistributionPlot` | SVG 分布图：Histogram（自动/手动 bin、nice ticks）、ScatterPlot、LinePlot（多 series polyline）、DistributionPage 网格布局多 panel、轴刻度与标题、独立 SVG 文档输出 |
| **KGML_vis** | `Bio.Graphics.KGML_vis` | KEGG KGML 通路图 SVG 渲染：KgmlCanvas 自动 bbox 缩放、gene/enzyme/ortholog rect、compound circle、map 虚线 rect、relation 按 rtype 着色（ECrel/PPrel/GErel/PCrel/maplink）、reaction 不可逆/可逆双向箭头、entry 标签开关、kgml_to_svg 便捷接口 |
| **Wise2** | `Bio.Wise` | GeneWise/ESTwise 输出解析、外显子/内含子/比对列、剪接相位、比特分数 |
| **PCD 质谱** | `Bio.PCD` | 质谱 PCD 解析（Scan/RT/PEPMASS）、峰列表、TIC/BPC 色谱图、m/z 过滤、前体离子 |
| **NMR** | `Bio.NMR` | NOE 距离约束（XPLOR/CNS）、二面角约束、化学位移表（BMRB-like）、NMRView .xpk、约束违反 |
| **Crystal** | `Bio.Crystal` | 小分子 CIF 解析、单胞参数/空间群、原子/化学键、分数↔笛卡尔变换、单胞体积/密度 |
| **RNA 二级结构** | `Bio.SeqUtils` (RNA) | Nussinov 动态规划算法、发夹环/内部环/凸出环/多环识别 |
| **Pathway** | `Bio.Pathway` | Species/Reaction（正负系数表示底物/产物）、System 化学计量矩阵（stochiometry）、Network 有向多图（source/sink/source_interactions）、Interaction；Graph/MultiGraph 带标签边图、BFS（bf_search）/DFS（df_search）遍历 |
| **phenotype** | `Bio.phenotype` | PlateRecord/WellRecord、logistic/Gompertz 生长曲线、CSV/JSON 解析 |
| **Cluster 数值聚类** | `Bio.Cluster` (cluster.c) | C 聚类库核心：8 种距离（欧氏[平方均值]/City Block/Pearson/绝对 Pearson/非中心/绝对非中心/Spearman/Kendall）、clusterdistance、层次聚类 treecluster（SLINK 单连接/完全/平均/质心连接）+ Tree cut/sort、kcluster（k-means/k-medians EM）、kmedoids、clustercentroids（均值/中位数/medoid）、somcluster 自组织映射、PCA（Golub-Reinsch SVD）、distancematrix、Record（Eisen Cluster/TreeView 格式读写 + 全套方法） |
| **Cluster 序列聚类** | `Bio.Cluster` | 距离矩阵、层次聚类、Newick 输出、轮廓系数 |
| **Variation** | `Bio.Variation` | SNP、突变检测、氨基酸替换、BLOSUM62/Grantham 矩阵 |
| **Application** | `Bio.Application` / `Align.Applications` | 命令行工具包装（ClustalW/Clustal Omega/Muscle/MAFFT）、参数管理 |
| **Bloom Filter** | Jellyfish/khmer 风格 | k-mer 计数、成员查询、误判率估算、近似去重 |
| **File 压缩** | `Bio.File` | 自动 gzip/bzip2 检测、透明压缩读写、文件操作接口 |
| **BGZF 块 GZIP** | `Bio.bgzf` | 解压 bgzf_decompress / parse_bam_from_bgzf；写入 bgzf_compress / BgzfWriter（固定与 dynamic Huffman DEFLATE（BTYPE=01/10）分块，逐块按体积选择 fixed/dynamic/stored，单块 payload ≤65505 字节，收尾 28 字节标准 EOF 块）、BgzfReader 随机访问（read(size)/readline/seek/tell）、虚拟偏移 bgzf_make/split_virtual_offset（coffset<<16｜uoffset，BAM/tabix 索引语义）、bgzf_blocks 块元数据扫描（start/block_length/data_offset/data_length）；修复 DEFLATE 位读取 LSB 位序、gzip CM/FLG 偏移、stored block LEN/NLEN 小端读取、BGZF trailer 位置计算等潜伏解压 bug |
| **Bio.NaiveBayes** | `Bio.NaiveBayes` | k-mer 频率朴素贝叶斯、Laplace 平滑、top-K 预测 |
| **Bio.kNN** | `Bio.kNN` | k 近邻监督分类器：Manhattan/Euclidean 距离、逆距离加权投票（d=0 精确匹配直返）、分类概率、留一法交叉验证、混淆矩阵、min-max/z-score 特征归一化（列/样本集） |
| **Bio.Markov** | `Bio.Markov` | 1/2/3 阶马尔可夫链训练、转移概率、序列对数概率、CpG 岛 log-odds 检测、稳态分布 |
| **Bio.LogisticRegression** | `Bio.LogisticRegression` | 二分类、Newton-Raphson、Hessian、操纵子预测示例 |
| **Bio.MaxEntropy** | `Bio.MaxEntropy` | IIS 训练、指示特征函数、softmax 归一化 |
| **Bio.NeuralNetwork** | `Bio.NeuralNetwork` | 前馈网络、反向传播、sigmoid 激活、XOR/iris 示例 |
| **Compound / ChemmineR** | `Bio.Compound` / ChemmineR | 分子式解析/分子量、SDF 解析、分子描述符、原子对指纹、Tanimoto/Dice 相似度、子结构搜索 |
| **GA 遗传算法** | `Bio.GA` | 种群初始化、适应度函数、锦标赛/轮盘赌选择、单点/两点交叉、变异、精英保留 |
| **Reduced AA** | `Bio.Align.Reduced` | RAD/Dayhoff/CHARM/SDM12 简化氨基酸字母表、序列比较、简化一致性 |
| **Statistics 基础** | `Bio.Statistics` | 描述统计、假设检验（Pearson/Spearman 相关、t/Wilcoxon/Mann-Whitney/Fisher/KS/chi2/ANOVA）、Z-score、log-rank、BH/Yekutieli/Bonferroni/Holm 校正 |
| **q-value / IHW** | qvalue / IHW | Storey's π₀ 估计（df=3 三次光滑样条 smoother / David Robinson 闭形式 bootstrap）、q-value、pFDR 有限样本校正、fdr.level 显著集、局部 FDR lfdr（probit/logit + 高斯 KDE）、经验 p 值 empPvals（池化/检验特异）、自助法；独立假设加权、协变量加权 Bonferroni、多协变量 |
| **multtest** | multtest | `mt.rawp2adjp` 九种边际 p 值校正（Bonferroni/Holm/Hochberg/Sidak 单步与步降/BH/BY/ABH 自适应 BH/TSBH 两阶段 BH，按 α 输出独立列与 h₀ 估计、NaN 末置与 na.rm 语义）、`mt.reject` 拒绝计数与定位、Westfall-Young 置换 maxT/minP 步降校正（观测统计量 + 置换零统计矩阵、经验边际 p、单调化） |
| **swfdr** | swfdr（Korthauer 等） | 协变量调节 π₀ 与 q-value：`lm_pi0`（logistic/linear 模型、λ 网格 π₀(λ)、unit.spline 等距三次样条与 smooth.spline df=3 两种光滑、自定义 λ 与 smooth_df、多协变量设计矩阵、[0,1] 阈值截断）、`lm_qvalue`（pFDR 有限样本校正、pfdr 开关）；science-wise FDR：`calculateSwfdr` 对 rounded/truncated p 值的 EM 估计（六个粗粒度箱 (0,.005]…(.045,.05]、Beta(α,β) 备择分布、精确 p 值的后验零假设指示 z、rounded 位置返 None、每箱期望零假设数 n0 与观测计数 n、自定义 pi0/alpha/beta 初值与迭代数）；内置完整 L-BFGS-B v2.3 有界约束优化器（BLAS/Linpack、Moré-Thuente 线搜索、有界中心差分数值梯度） |
| **Nexus** | `Bio.Nexus` | NEXUS 格式解析、数据矩阵、发育树、距离矩阵 |
| **Stockholm 兼容层** | `Bio.Stockholm` (legacy) | Stockholm/Pfam 比对解析、二级结构注释、百分比一致性、保守性分析 |
| **MAF 兼容层** | `Bio.Align.MAF` (legacy) | 宽松 MAF 块解析、选择/过滤、百分比一致性、统计分析 |
| **Mauve 兼容层** | `Bio.Align.Mauve` (legacy) | 历史 MAF-like 块、LCB 重排摘要、倒位/断点检测、覆盖率、BED 导出 |

---

## Bioconductor 系列功能

### 核心基础设施与数据容器

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **ExperimentHub** | ExperimentHub | 数据中枢元数据与查询层：`EhResource`（title/species/taxonomy_id/genome/description/dataprovider）、`eh_filter_species`（物种子串匹配，忽略大小写）、`eh_filter_taxonomy`（taxonomy_id 精确匹配）、`eh_search`（跨标题/物种/基因组/描述/数据提供方关键字搜索）、`eh_cache_root`（`<home>/.cache/ExperimentHub` 默认缓存根） |
| **Biobase** | Biobase | ExpressionSet、AnnotatedDataFrame、数据归一化、log2 转换 |
| **S4Vectors** | S4Vectors | Rle 游程编码、DataFrame 数据框、Hits 匹配数据结构 |
| **BiocGenerics** | Bioconductor BiocGenerics | NA 处理、排序、集合运算、匹配、表统计 |
| **BiocParallel** | BiocParallel | 任务分块、并行求和/均值、进度追踪 |
| **IRanges** | IRanges | 整数区间操作、集合运算、重叠检测、findOverlaps 高级类型、nearest、coverage、距离矩阵 |
| **GenomicRanges** | GenomicRanges | GRanges、复合特征、区间操作、集合运算、precede/follow、coverage、distance_to_nearest、gaps/reduce/disjoin/setdiff/promoters/trim |
| **GRangesList** | GenomicRanges | 命名复合基因组特征、split/unlist/relist、逐组区间变换、并行集合运算、特征级重叠/最近邻/覆盖度 |
| **plyranges** | plyranges | dplyr-like tidy verbs for GRanges: filter/mutate/select/arrange/rename/group_by+summarise/join_by、metadata 管理 |
| **GenomicAlignments** | GenomicAlignments | GAlignments 对象、coverage 计算、summarizeOverlaps、pileup 操作 |
| **GenomicFiles** | GenomicFiles | 分布式按区间扫描 BAM/BED/VCF、批量查询、归约、覆盖度 |
| **SummarizedExperiment** | SummarizedExperiment | 多维基因组数据容器、Assays、行/列操作 |
| **RangedSummarizedExperiment** | SummarizedExperiment | GRanges/GRangesList 行范围、复合特征精确重叠/最近邻、覆盖度、区间变换与协调子集 |
| **TreeSummarizedExperiment** | TreeSummarizedExperiment | 行/列树、节点链接、树节点子集、祖先/后代查询、层级聚合 |
| **SingleCellExperiment** | SingleCellExperiment | 多 assay 管理、降维（PCA/t-SNE/UMAP）、size factors、归一化 |
| **SpatialExperiment** | SpatialExperiment | 空间转录组学数据结构、空间坐标管理、图像数据、spots 过滤 |
| **MultiAssayExperiment** | MultiAssayExperiment | 多组学数据协调、实验协调、样本映射、跨实验子集 |
| **RaggedExperiment** | RaggedExperiment | 参差突变数据（Missense/Nonsense/Frame_Shift/Splice_Site 等）、基因×样本稀疏矩阵、TMB 每 Mb 计算、按基因/样本/突变过滤、LoF 识别 |
| **DelayedArray / DelayedMatrixStats** | DelayedArray | 懒加载操作、分块处理、row/col 统计（mean/var/sd/median/min/max/sum）、NA 处理、子集操作 |
| **SparseArray / Matrix** | SparseArray / Matrix | N 维规范化 COO、重复坐标合并、R 列主序、切片/置换/绑定、稀疏算术与矩阵乘法；CSC/CSR 格式、矩阵运算、范数 |
| **MatrixGenerics / beachmat** | MatrixGenerics / beachmat | rowMeans/colMeans、rowVars/colVars、rowMedians/colMedians、rowMad/rowCounts/rowAnys/rowAlls；列/行块处理、线性迭代器、子集/转置/绑定 |
| **BiocNeighbors / BiocSingular** | BiocNeighbors / BiocSingular | KMKNN/Annoy/BruteForce 最近邻、欧几里得/曼哈顿/余弦；Exact/IRLBA/Randomized SVD |
| **GenomeInfoDb** | GenomeInfoDb | 基因组构建、染色体信息、着丝粒位置、染色体臂、标准染色体筛选 |
| **Biostrings** | Biostrings | 生物序列字符串操作：字母表、反向互补、翻译、模式匹配、PDict 字典匹配、vcountPattern/vmatchPattern、pairwiseAlignment、核苷酸/蛋白质频率 |
| **InteractionSet** | InteractionSet | 染色质互作数据：Anchor/InteractionSet 结构、Hi-C 互作矩阵、区域对操作、距离计算、重叠检测 |
| **SeqArray** | SeqArray | GDS 层级容器（GdsNode/GdsFile 路径寻址、GdsInt/Double/String/Int2D/Int3D 值类型）、seqVCF2GDS VCF 导入（样本/变异/基因型三节点）、SeqVarData 过滤视图（seqSetFilter 语义：sample/variant/chrom/range 过滤与 reset）、基因型剂量提取（0/1/2 计数、-1 缺失、单倍型/多等位基因/缺失处理）、allele_frequencies/missing_rates/summary（seqSummary）与 apply_per_variant 逐变异统计 |
| **BAM 记录解析** | htslib/pysam | BAM 二进制比对记录解析（标准 htslib 布局）：32 字节核心头（bin_mq_nl/flag_nc 打包）、CIGAR、4-bit 序列解码（=ACMGRSVTWYHKDBN）、Phred 质量、辅助 tags（A/c/C/s/S/i/I/f/Z/H/B 数组类型）、flag 位解码（paired/proper/unmapped/reverse/read1/read2/secondary/supplementary/qcfail/duplicate）、cigarstring；**写出**：`BamFile::to_bam_bytes`（未压缩 BAM 编码，header + 32 字节核心头 + qname/CIGAR/4-bit seq/Phred qual/aux tags 的逆向序列化）+ `to_bgzf_bytes`（BGZF 固定 Huffman 压缩，不可压缩块回退 stored）；B 数组 tag 保留 `B:c/B:C/B:s/B:S/B:i/B:f` 子类型，SAM 文本与 BAM 字节双向 round-trip；`BamRecordReader` 逐条读取 BGZF BAM（大文件分块，内存 O(1) 记录） |
| **BAM 比对几何** | htslib/pysam | BAM 记录比对几何：`reference_start`/`reference_end`（0-based）、`get_reference_positions`（full_length 时 I/S 置 None、D/N 跳过）、`get_overlap`（与半开区间的对齐碱基重叠数，M/=/X 计数）、`get_aligned_pairs`（query↔ref 坐标对，matches_only 过滤）、query 访问器（`query_sequence`/`query_qualities`/`query_length`/`infer_query_length` CIGAR 推导 M+I+S+=+X）；长 CIGAR（>65535 op）按 htslib 规范以 `kS mN` 占位 + `CG:B:I` 存储，解析时自动展开并消费 CG |
| **BAM pileup** | htslib/pysam | BAM 比对堆垛（`pileup`）：按参考位置产出一列覆盖 reads，每条给出 `query_position`（D/N 为 None）、`is_del`/`is_refskip`（htslib 的 N 同时置双标志的语义）、`indel`（前一个碱基后的 I 正 / D 负长度）；支持 `stepper`（all/samtools/nofilter）、`flag_filter`、`ignore_overlaps`、`ignore_orphans`、`min_base_quality`、`max_depth`、`truncate`，默认对齐 pysam；按起止事件维护活动 reads，避免每个参考位重扫全部记录；`pileup_modified_bases` 解析 MM/ML 并输出每 read 的修饰碱基 |
| **BAM mpileup** | htslib/samtools | `mpileup`（`samtools/bcftools mpileup` 标准表格输出）：基于 `pileup`（`stepper="all"`）按参考位置产出 6 列 `chrom`/`pos`(1-based)/`ref_base`/`depth`/`bases`/`quals`，`depth` 为发出的碱基标记数（`^`/`$`/indel 标记不占）；活性 span 内全部碱基被质量阈值滤除的位置输出 depth 0 行（bases/quals 为 `*`）；bases 编码 `.`/`,`（正/负链匹配）、`A..T`/`a..t` 错配、`N`/`n` 未知碱基、`>`/`<`（正/负链 N refskip）、`*` 缺失、`^`+mapq 读起始、`$` 读结束、`+<len><seq>` 插入 / `-<len><ref>` 缺失标记（对位 htslib `mplp_func`；相邻同向 indel 合并、D 区间末的 I 挂区间末位置）；quals 每碱基一 Phred+33 字节，D/N 标记占一个质量字节（指向下一未消费碱基），尾部无指向碱基的 D/N 整条不渲染；`min_base_quality`（samtools `-Q`）/`min_mq`（samtools `-q`）过滤；base 谱 `MpileupLine::base_counts`（A/C/G/T/N 分列计数：`.`/`,` 计入参考碱基、大小写合并、`^` 跳过其 mapq 字节、indel 序列不计）与 qual 谱 `MpileupLine::qual_phreds`（逐碱基 Phred） |
| **BAM 统计** | htslib/samtools | `flagstat`（`bam_stat.c` 的 16 项 flag 分类计数：primary/secondary/supplementary/paired/read1/read2/proper/both-mapped/singleton/mate-diff-chr 等）+ `idxstats`（`bam_index.c` 的每参考序列 mapped/unmapped 计数 + `*` 未定位桶）；`bam_sort` 为稳定自底向上归并排序（O(n log n)） |
| **BAM index (BAI)** | Rsamtools（HTSlib） | BAI（`.bai`）索引解析：magic、n_ref、每参考序列 fixed-size bin 层级 + 16 kb linear index、末尾 n_no_coor；`bai_reg2bins` 区间→bin 映射、`bai_query` 按半开区间返回 BGZF 虚拟偏移块（配合 `BgzfReader::seek` 随机访问）；`BamIndexedFile::open/fetch` 只解析头部并按 BAI chunks seek 取记录，`build_bai_from_bgzf` 用真实虚拟偏移构建索引；多块 fetch 与 `fetch_all`（until_eof）已覆盖，`index_format` 自动识别 BAI/TBI/CSI |
| **Tabix (.tbi)** | Rsamtools（HTSlib）/ htslib tabix | Tabix 索引解析：header（format/col_seq/col_beg/col_end/meta/skip/l_nm/序列名）+ 共享 BAI binning；`tabix_query` 按半开区间返回压缩块虚拟偏移；`build_tabix_index_from_bgzf` 生成真实偏移索引，`tabix_compress`/`tabix_index` 提供 pysam 风格入口，`VcfIndexedFile::fetch` 按 chunk seek 读取 VCF.gz |
| **bcftools ops** | bcftools | bcftools 式变体操作：`vcf_filter_pass`/`vcf_filter_min_qual`/`vcf_filter_tag`/`vcf_exclude_tag`（filter/view -i/-e）、`vcf_view_snps`/`vcf_view_indels`（view -v）、`vcf_merge`/`vcf_concat`（merge/concat + sort）、`vcf_isec`/`vcf_isec_complement`/`vcf_union`（isec 交集/补集/并集，chrom:pos:ref:alt 键匹配）、`vcf_norm_split`/`vcf_norm_merge`（norm -m -/+ 拆分/合并多等位；拆分时重映射 GT/AD/PL）、`vcf_sort`（chrom+pos 排序）、`vcf_query_basic`/`vcf_query_info`（query -f 字段抽取）、`vcf_stats`（stats：SNP/indel/MNP/多等位/PASS/FAIL 计数 + qual 均值）、`bcftools_stats_text`（`bcftools_stats.mbt`：bcftools stats 默认模式完整段 SN/TSTV/SiS/AF/QUAL/IDD/ST/DP，与 bcftools 1.21 golden 逐字节对拍；限制为无 `-s` 样本拆分与 FT/PSC 段、无头部注释与 ID 文件行）；**view -i/-e 表达式引擎**（`bcftools_expr.mbt`，递归下降 + AST，对位 bcftools 1.21 golden）：标识符 QUAL/POS/CHROM/REF/ID/FILTER/ALT/TYPE/N_ALT/N_SAMPLES/N_MISSING/INFO/&lt;TAG&gt;/FMT/&lt;TAG&gt;/裸 &lt;TAG&gt;/GT，运算符 `> >= < <= ==/=` `!=` `+ - * /` `&&` `||` `!` 与括号（`!` 与负号绑定紧于比较），数组比较 any 语义（`!=` 为全部不匹配）、MIN/MAX/AVG/MEAN/MEDIAN/STDDEV/SUM 聚合（忽略缺失）、ABS/STRLEN、`[i]` 下标（数组越界缺失、标量返回原值）、GT 特殊比较 `GT="het"/"hom"/"ref"`（任一样本）、缺失 tag 比较为 false |
| **CRAM** | htslib/pysam | CRAM 3.0 格式：`parse_cram`（magic + version + ref/压缩/stream 头 + SAM header + 记录体）、`CramFile::to_cram_bytes`（逆向序列化，round-trip）、`CramFile::to_sam`/`CramRecord::to_sam_line`（CRAM→SAM 文本）、`CramRecord::to_bam_record`/`CramFile::to_bam`（CRAM→BAM 转换）、flag 位解码（paired/proper/unmapped/reverse/read1/read2）、ITF-8/LTF-8 变长整数编码解码（`itf8_encode`/`itf8_decode`/`ltf8_encode`/`ltf8_decode`） |
| **CSI 索引** | htslib | CSI（Coordinate Sorted Index，VCF/BCF 的伴侣索引）：`parse_csi`（magic `CSI\1` + min_shift/n_lvls/l_aux + 每参考序列 `bin/loffset/n_chunk/chunks`，末尾 `n_no_coor`，无线性索引）+ `csi_reg2bins`（区间→bin 映射，按 min_shift/depth 泛化的 htslib `hts_reg2bins`）+ `csi_query`（按半开区间返回覆盖 chunks + 沿最深 bin 上溯取 loffset 的 `min_off`）；`serialize_csi` 逆序列化，`build_csi_from_bgzf`/`csi_index` 生成真实偏移索引，`BcfIndexedFile::fetch` 按 CSI chunk seek 读取 BCF.gz |
| **bedtools 区间运算** | bedtools | 基因组区间算术：`IntervalTree`（居中式区间树，build/重叠查询）、`bedtools_merge`（同染色体 book-ended 合并，-d 0 语义）、`bedtools_intersect`（≥1bp 重叠，-u 式全 A 去重）、`bedtools_intersect_wo`/`_wao`/`_loj`（`-wo` 报 A+B+重叠 bp、`-wao` 全 A 含无重叠的 null B+0、`-loj` 左外连接报 A+B 无重叠列）、`bedtools_intersect_overlap`（默认交集区间）、`bedtools_intersect_v`（`-v` 无重叠的 A）、`bedtools_intersect_count`（`-c` 计数，别名 `map_count`）、`bedtools_intersect_wb`（`-wb` 输出 B）、`bedtools_intersect_either`（`-e` 任一比例满足）、`bedtools_closest`（每个 A 找最近 B：重叠 0、下游正/上游负的**带符号**距离，gap+1 偏移，默认 ALL_TIES 平局全报）、`bedtools_window`（B 落在 A 的 `[start-w, end+w)` 窗口内即报告）、`bedtools_coverage`（每个 A 的重叠 count/覆盖碱基数/长度/覆盖比例）、`bedtools_genomecov_bg`（差分事件扫描成 depth≥1 的 bedgraph 段）、`bedtools_subtract`/`complement`（区间差/基因组空隙，需 genome 大小）、`bedtools_flank`/`shift`/`slop`（侧翼/平移/两端扩展，按 chrom 边界 clamp）、`bedtools_intersect_frac`/`_frac_b`/`_reciprocal`（`-f` A 比例 / `-F` B 比例 / `-r` 互惠比例）、`bedtools_intersect_stranded`/`_opposite_strand`（`-s` 同链向 / `-S` 反向链）、`bedtools_map`（数值 count/sum/mean/min/max/median/absmin/absmax/stdev/sstdev/count_distinct；字符串 mode/antimode/distinct/distinct_only/collapse/concat/first/last）、`bedtools_groupby`（数值 `-o` 聚合）+ `bedtools_groupby_text`（字符串 `-o` 聚合）、`bedtools_jaccard`（区间 Jaccard 指数 + 交点计数）、`bedtools_makewindows`/`bedtools_makewindows_count`（固定大小/固定数量窗口生成）、`bedtools_reldist`（相对距离分布直方图，A 中点相对相邻 B 中点的归一化距离，0.01 分箱）、`bedtools_getfasta`（按区间抽 FASTA 子序列）、`bedtools_nuc`（区间碱基组成 A/C/G/T/N/other 计数 + %AT/%GC）、`fisher_exact`/`bedtools_fisher`（Fisher 精确检验：超几何双侧 p 值 + 区间重叠 2×2 表） |
| **VCF（文本 VCF）** | pysam（VariantFile） | VCF 文本解析与写出：`parse_vcf`（`##` 元信息头 + `#CHROM` 固定头 + 记录，INFO/FILTER/FORMAT/样本解析，`is_snp`/`is_insertion`/`is_deletion`/`get_genotype`）、`VcfFile::to_string`（VariantFile.write 写出：元信息头 `<...>` 结构重建 + 固定头 + 记录往返序列化） |
| **BCF（二进制 VCF）** | Rsamtools（HTSlib）/ bcftools | BCF2.2 二进制解析：magic `BCF\2\2`、l_text 头部文本（FILTER/INFO/FORMAT/contig/sample 字典由解析文本隐式得到）、record 32 字节固定头 + shared 块（ID/REF+ALT/FILTER/INFO）+ indiv 块（FORMAT/samples）的 typed 值解码（size byte `count<<4|type`、int8/16/32、float32、char、null/flag）、GT 相位解码；`BcfFile::to_bcf_bytes` 逆序列化回 BCF 字节（round-trip） |
| **VCF/BCF 统一打开** | pysam（VariantFile） | `open_variant` 自动识别裸 VCF / BGZF VCF / 裸 BCF / BGZF BCF；`open_indexed_variant` 按 `.tbi`/CSI magic 分派到 `VcfIndexedFile`/`BcfIndexedFile`，统一 `fetch(contig,start,stop)` 使用 1-based VCF 区间 |
| **FASTA .gzi** | pyfaidx / bgzip | `parse_gzi`/`build_gzi_from_bgzf` 解析与生成 BGZF 块偏移表（支持多流拼接流）；`GziFasta::open/fetch` 扫描块表将全局 `.fai` 解压偏移映射为各流 BGZF 虚拟偏移，跨行/跨块/跨流读取子序列与 `fetch_all` 整条读取 |
| **samtools/bcftools argv 分派** | pysam | `samtools_run`/`bcftools_run` 解析 argv 子命令（sort/view/flagstat/idxstats/depth/ampliconstats/index/faidx/dict/quickcheck/fastq/addreplacerg；view/filter/norm/sort/roh/consensus/gtcheck/query/stats/index/head/call），`samtools_merge_inputs`/`bcftools_merge_inputs` 处理多输入；补 `astats`、标准 flagstat 与完整 stats 段输出（SN/TSTV/SiS/AF/QUAL/IDD/ST/DP，对位 bcftools 1.21 golden）；`ampliconstats`/`consensus`/`gtcheck` 通过可选载荷 `bed=`/`reference=`/`second=` 跑真实内存算法，`csq` 通过 `reference=`+`annotation=`（GFF3 CDS）做后果注释并写入 BCSQ INFO；`samtools view` 支持 `-b`（BGZF BAM 字节）/`-h`/`-H`/`-F`/`-f`/`-q`（默认输出无 header 的 SAM），`bcftools view` 支持 `-v`（类型）/`-s`（样本，含 `^` 排除）/`-r`（区域）/`-i`/`-e`（完整表达式引擎：QUAL/POS/CHROM/REF/ID/FILTER/ALT/TYPE/N_ALT/N_SAMPLES/N_MISSING/INFO|FMT|裸 tag/GT 分类、算术与逻辑运算、聚合函数与下标）；`samtools merge`/`bcftools merge` 通过 `inputs=` 多载荷接入，`bcftools isec` 通过 `second=` 支持交集与 `-C`/`-c` 差集，`samtools coverage`/`bedcov` 输出 contig/BED 区间覆盖统计；`bcftools query -f` 支持 `%CHROM/%POS/%ID/%REF/%ALT/%QUAL/%FILTER/%GT/%INFO/<KEY>` 与 `[...]` 样本展开（扩展占位符：`%END`、`%TYPE` 固定序组合、`[]` 内裸 tag 读样本 FORMAT、无 `[]` 的 `%FORMAT/<KEY>` 渲染 FORMAT 区域加 `/KEY` 尾缀、无 `[]` 裸 tag 读站点 INFO；未定义 tag 与 `[]` 外 `%GT` 按 bcftools 报错；样本分隔仅在上一段渲染未以 tab/换行结尾时自动补 tab），`samtools fixmate`/`markdup` 复用已有实现、`reheader` 通过 `header=` 载荷重解析引用后替换，`bcftools concat` 通过 `inputs=` 复用 `vcf_concat`、`samtools subsample` 支持 `-s FLOAT`（read name FNV 哈希确定性采样），`samtools depth` 支持 `-a`（含零深度位点）与 `-b` BED 区间，`bcftools view -R` 通过 `regions=` 载荷按区域列表过滤，`bcftools annotate -a/-c` 支持 VCF（`second=`）与 BED（`bed=`）的 INFO 注释，`samtools view -c` 计数与 `-L` BED 过滤，`bcftools norm -f` 用 `reference=` 校验 REF，`bcftools reheader` 通过 `header=` 载荷替换 VCF 表头、`samtools cat` 通过 `inputs=` 复用 `bam_merge`，`samtools mpileup` 支持 `-r` 区域与 `reference=`（缺参考时 REF 列为 N）、`-q`（min MQ）与 `-Q`（min BQ，默认 13 对齐 samtools），输出标准 6 列（含 depth 与活性 span 内零深度 `* *` 行），`samtools sort -n/-t`、`samtools split`（RG 分节）与 `bcftools convert`（VCF→BCF 核心字段）；全部内存输入输出 |

### 注释与基因组数据库

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **AnnotationDbi** | AnnotationDbi | 通用注释数据库接口、ID 映射、GO/KEGG 注释管理 |
| **AnnotationFilter** | AnnotationFilter | 染色体筛选、生物类型过滤、区域重叠检测、符号模式匹配 |
| **AnnotationHub** | AnnotationHub | 中心化注释资源、按类型/提供者/基因组/关键词搜索 |
| **ensembldb** | ensembldb | Ensembl 注释数据库、基因/转录本/外显子/CDS 检索、biotype 过滤 |
| **TxDb / GenomicFeatures** | GenomicFeatures | GTF 解析、Gene/Transcript/Exon/CDS 提取、UTR/内含子计算、启动子提取、区域查询 |
| **BSgenome** | BSgenome | 基因组序列数据库、染色体序列检索、子序列提取、链特异性基因提取 |
| **biomaRt** | biomaRt | 基因 ID 映射、基因注释查询、批量查询、外部数据库映射 |
| **GEOquery** | GEOquery | GEO 数据获取、Series Matrix、SOFT 解析、ExpressionSet 转换 |
| **rtracklayer** | rtracklayer | BED/WIG/BEDGraph/GFF 解析与写入、GRanges 转换、Chain liftOver、BigWig 二进制（见 Align/基因组文件表） |
| **UCSC Chain / liftOver** | rtracklayer | Chain 格式解析、基因组坐标 liftOver 转换、链段查找、染色体间映射 |
| **rhdf5** | rhdf5 | HDF5 文件支持、数据集读写、组管理、属性操作 |
| **GenomicScores** | GenomicScores | GScores 位置特异性分数检索：多 population 安装（phastCons/phyloP 风格 per-chromosome 存储）、score_at 单碱基查询（step 常数/linear 线性两种插值、首碱基前 NaN、末尾截断）、range_score 区间汇总（mean/min/max/median）、多 population 默认切换、gscores_fetch GRanges 风格批量抓取、染色体增量合并（位置对齐去重） |

### 差异表达分析

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **DESeq2** | DESeq2 | size factors 归一化、分散度估计、负二项 GLM 拟合、Wald 检验、LFC 收缩、VST 方差稳定化变换、PCA 可视化 |
| **apeglm** | apeglm | 负二项 GLM、自适应经验贝叶斯 Cauchy/Student-t 先验、MAP、Laplace 后验 SD/区间、FSR/FSOS/s-value |
| **edgeR** | edgeR | DGEList、精确检验、GLM 拟合、准似然 F 检验、camera/roast 基因集检验 |
| **limma** | limma | 线性模型拟合、经验贝叶斯、voom 变换、RPKM/CPM/quantile 归一化、ComBat/removeBatchEffect 批次校正、treat 严格检验、camera/cameraPR 竞争性基因集检验 |
| **variancePartition** | variancePartition | 重复测量线性混合模型、ML/REML 方差分量、BLUP、precision weights、dream contrast、Satterthwaite 检验、BH-FDR |
| **dreamlet** | dreamlet | sample×cell-type pseudobulk、TMM、cell/sample/gene 过滤、logCPM、Poisson/voom precision weights、分 cell-type 重复测量模型、study-wide FDR |
| **DEXSeq** | DEXSeq | 差异外显子使用、计数归一化、统计检验、结果过滤 |
| **DRIMSeq** | DRIMSeq | Dirichlet-multinomial 模型、Wald 检验、比例计算、counts 过滤、BH-FDR、显著基因提取 |
| **baySeq** | baySeq | 负二项模型、分散度估计、Gamma 先验、对数似然比、后验概率、MAP |
| **NOISeq** | NOISeq | TMM/RPKM/上四分位归一化、NOISeqBio 噪声鲁棒差异 |
| **glmGamPoi** | glmGamPoi | size factors 估计、伪批量聚合、IWLCS 迭代加权最小二乘、Wald 检验、BH-FDR |
| **fishpond (Swish)** | fishpond | Mann-Whitney-Wilcoxon 秩和统计、置换检验、BH-FDR、log2FC 方向判定 |
| **ALDEx2** | ALDEx2 | Dirichlet Monte Carlo 组成型差异丰度、六类 denominator、Welch/Wilcoxon、effect/overlap、Aitchison 距离 |
| **DirichletMultinomial** | DirichletMultinomial | Dirichlet-multinomial 概率、有限混合 EM/BFGS 聚类、Laplace/AIC/BIC 选 K、生成式分组分类、ROC |
| **ANCOMBC** | ANCOMBC | 采样比例估计、对数比偏差校正、参考特征选择、Welch t 检验、ANCOM W 统计量、BH-FDR |
| **metagenomeSeq** | metagenomeSeq | 零膨胀模型、归一化、零膨胀概率计算、差异检验 |
| **zinbwave** | zinbwave | 零膨胀负二项低维模型、cell/gene 协变量与 offset、latent factors、dispersion shrinkage、observational weights |
| **DSS** | DSS | RNA-seq 差异表达 Wald 检验 + BH-FDR；差异甲基化 DML/DMR 检测 |
| **methylGSA** | methylGSA | 甲基化基因集分析：CpG→基因最小 p 值聚合、methylRRA-OLS（均值 -log10 统计 + 经验 p 值）、methylRRA-Robust（Robust Rank Aggregation Beta 顺序统计量）、BH-FDR 多重检验校正 |
| **tradeSeq** | tradeSeq 1.27.0 | gene × cell 计数合同、cell × lineage 拟时间/权重、多 lineage 负二项 GAM、惩罚 B-spline、五类 Wald 检验、Slingshot 直连 |
| **stageR** | stageR | 两阶段检验（筛选+确认）、Simes 聚合、BH-FDR、Holm 步降、OFDR 控制、Dte/Dtu |
| **EBSeq** | EBSeq | 经验贝叶斯差异表达、负二项模型、PPDE 后验概率、Laplace 近似边际似然、Stirling lgamma 近似 |
| **RankProd 3.28.0** | RankProd | 秩积/秩和差异表达：全配对或随机配对（k1×k2 组间样本配对逐对排名）、几何均值 RP / 算术均值 RS、Eisinga rankprodbounds 精确解析 p 值（上下界 + 几何均值插值，无需置换）与骰子和分布、pfp 预测假阳性百分比、R 式平均秩 RPrank/RSrank、topGene 显著表（cutoff/num.gene、pfp/pval、四位有效数字 prettyNum）、单类配对分析、NA 最小有效配对过滤、可复现 32 位 LCG 零重抽 |
| **kallisto-lite 伪比对定量** | kallisto (Bray et al. 2016) | `kallisto_lite.mbt`：转录组 k-mer 索引（k-mer→兼容转录本集合）、伪比对等价类（read 全部 k-mer 兼容集合交集）、EM 分摊估计（α/有效长度权重迭代至收敛）、est_counts/TPM/有效长度输出 Salmon 风格 quant.sf、与 tximport 闭环 |
| **MOFA2** | MOFA2 | 多组学因子分析 v2：稀疏贝叶斯因子模型、EM 算法、ARD 自动相关性确定、多视图数据整合（转录组/甲基化/蛋白质组等）、因子数自动推断 |

### 单细胞分析

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **AnnData** | anndata (Python) | 单细胞数据容器（scanpy 生态地基）：`AnnData`（`x` 主矩阵 n_obs×n_vars、`obs`/`variables` 注释、`layers`/`obsm`/`varm`/`obsp`/`varp`/`uns`、`obs_names`/`var_names`）、`shape`/`n_obs`/`n_vars`、`set_obs`/`set_var`/`set_layer`/`set_obsm`/`set_obsp` 链式赋值、`subset`（obs×var 索引切片，X/layers/obs/var/obsm/obsp 同步重索引）、`copy`（深拷贝） |
| **scanpy 预处理** | scanpy (Python) | scanpy `preprocessing` 核心：`scanpy_normalize_total`（每细胞文库归一化到 target_sum）、`scanpy_log1p`（`ln(1+x)`）、`scanpy_scale`（每基因 z-score ddof=1 + `max_value` 裁剪）、`scanpy_highly_variable_genes`（Seurat flavor：log 分散度/log1p 均值、`n_bins` 等宽分箱 + 箱内 z-score、cutoff min_disp/min_mean/max_mean） |
| **scanpy 差异表达** | scanpy (Python) | scanpy `tools` 核心（第一批）：`scanpy_rank_genes_groups`（Welch t-test 差异表达——每基因比 `ref` vs `target` 两组，返回 t 统计量/p 值/两组均值/log2 倍率，p 值经 `stat_pvalue_t` 正态近似） |
| **scanpy IO** | scanpy (Python) | scanpy `read_10x_mtx`：Matrix Market 坐标解析 + features/barcodes → `AnnData`（转置、var_names、make_unique、gex_only）；**自动 gunzip** 处理 `.gz` 输入 |
| **gzip** | RFC 1952 | `gzip_decompress` / `gunzip_if_needed`：标准 gzip 解压（复用 bgzf 的 DEFLATE 解码器） |
| **scanpy PCA** | scanpy (Python) | scanpy `pp.pca`（sklearn 约定）：中心化列 + 协方差 Lanczos top-k 特征分解 → `ScanpyPca`（细胞坐标 `coords`、基因载荷 `loadings`、`variance_ratio`） |
| **scanpy neighbors** | scanpy (Python) | scanpy `pp.neighbors`（`method="umap"`）：欧氏距离 kNN + UMAP fuzzy simplicial set（`smooth_knn_dist` rho/sigma 二分找 perplexity、 membership strengths、fuzzy union `d+dᵀ−d∘dᵀ`）→ 对称连接矩阵 |
| **scanpy regress_out** | scanpy (Python) | scanpy `pp.regress_out`（数值协变量）：R=[1\|cov] 最小二乘去混杂，coeff=gram⁻¹RᵀX、resid=X−R·coeff（含截距） |
| **scanpy louvain** | scanpy (Python) | scanpy `tl.louvain`（模块度局部移动）：消费稀疏 `SparseGraph`，Blondel 增益公式 `ΔQ=(k_in(B)−k_in(A))/m − k_u(Σtot(B)−Σtot(A)+k_u)/(2m²)`，重标 0..k−1 |
| **scanpy diffmap** | scanpy (Python) | scanpy `tl.diffmap`：对称随机游走 `D⁻½AD⁻½` 的稀疏 Lanczos top-k 特征分解 → `ScanpyDiffmap`（`eigen_basis` 扩散坐标、`eigen_values`） |
| **scanpy leiden** | scanpy (Python) | scanpy `tl.leiden`（连通性精化）：Louvain 局部移动 + 诱导子图拆分断开社区，保证每个社区连通 |
| **scanpy dpt** | scanpy (Python) | scanpy `tl.dpt`（扩散伪时间）：`Σ_t λ_t/(1−λ_t)·(ψ_t(i)−ψ_t(root))²`，从根出发累加扩散距离 |
| **scanpy paga** | scanpy (Python) | scanpy `tl.paga`：簇间连通度按随机图零模型归一（`v/((es_i·n_j+es_j·n_i)/(n−1))`，clamp [0,1]） |
| **scanpy umap** | umap-learn | scanpy `tl.umap`（2D 嵌入）：谱初始化 + 逐边吸引/负采样排斥的随机梯度下降（umap-learn 的 optimize_layout_euclidean 移植） |
| **Signac** | Signac | 单细胞 ATAC-seq 分析核心：`signac_feature_matrix`（Tn5 片段 → 峰 × 细胞计数矩阵，片段与其重叠的每个峰各计一次，按 cell barcode 归列）、`signac_tss_enrichment`（TSS 中心窗口片段数 ÷ 两侧侧翼窗口均值，启动子相对富集 QC）、`signac_nucleosome_signal`（单核小体 147–294bp / 无核小体 <147bp 片段比值，片段长度周期性 QC） |
| **scuttle 1.23.1** | scuttle | batch-aware median/MAD 异常值、subset per-feature QC、重叠 feature-set 聚合、精确无放回 count downsampling、batch/block coverage 等化 |
| **scrapper** | scrapper | 批次感知 RNA QC、大小因子清洗与居中、log-normalization、LOWESS 方差趋势、HVG 选择、多因子 pseudo-bulk |
| **scran** | scran | 单细胞归一化 sum_factors、SNN 图构建、Leiden 聚类、差异标志物 |
| **bluster 1.23.0** | bluster | 多起点 K-means、精确 KNN 与加权 SNN 图、Louvain 聚类、two-step 量化聚类、Rand/ARI、silhouette、purity、RMSD、modularity、bootstrap 稳定性 |
| **FlowSOM 2.21.0** | FlowSOM | 规则网格 SOM、KWSP/random/PCA 初始化、四类距离、分阶段 MST 邻域、meta-clustering 与自动 elbow、节点 MFI/CV/SD/MAD/阳性率、MAD outlier |
| **clusterExperiment** | clusterExperiment | clusterMany 参数网格集成、makeConsensus 共聚类矩阵+一致性聚类、makeDendrogram 聚类树、mergeClusters 显著性合并（Welch t-test+BH-FDR）、RSEC 流水线 |
| **SC3** | SC3 | PCA 降维、k-means 聚类、轮廓系数评估、间隙统计量、共识聚类 |
| **ConsensusClusterPlus** | ConsensusClusterPlus | 癌症亚型识别、稳定性评分、最优聚类数选择 |
| **apcluster 1.4.15** | apcluster | Affinity Propagation 亲和传播（Frey & Dueck 2007）：responsibility/availability 消息传递 + 阻尼迭代、exemplar 代表点识别、negDistMat（Minkowski^r/平方欧氏）/expSimMat（高斯 RBF）/linSimMat/corSimMat（Pearson/Spearman）相似度矩阵、中位数偏好、per-point 偏好、apclusterK 偏好二分定 K + 最近 exemplar 剪枝合并、确定性噪声 runs |
| **Seurat** | Seurat | LogNormalize、高可变基因、PCA、图聚类、UMAP、差异标志物、FindIntegrationAnchors/IntegrateData 跨样本整合 |
| **Batchelor** | Batchelor | rescaleBatches 缩放校正、mutual nearest neighbor、fastMNN 多批次校正、批次混合评分 |
| **scDblFinder 1.27.6** | scDblFinder | top-variable 特征、library/PCA、随机或跨 cluster 人工 doublet、kNN/cxds 特征、迭代正则化 logistic 分类、capture 分层、homotypic 修正 |
| **DropletUtils 1.33.0** | DropletUtils | Simple Good-Turing ambient profile、knee/inflection 曲线追踪、multinomial/Dirichlet-multinomial 概率、alpha 估计、Phipson–Smyth p 值、emptyDrops |
| **decontX** | decontX | cluster-native/contaminant 多项式混合、Beta/Dirichlet 先验 EM、empty-droplet background、计数分解 |
| **celda** | celda `celda_CG` | 细胞群与基因模块联合聚类、分层 Dirichlet-multinomial、collapsed likelihood、EM/Gibbs、多链、K/L 网格选择 |
| **miloR** | miloR | 精确 KNN 图、精炼重叠邻域、邻域×样本计数、NB-GLM/Wald 检验、BH 与四种 graph spatial FDR |
| **muscat 1.27.4** | muscat | gene × cell 严格合同、五类 cluster-sample 伪批量、任意满秩设计/多 contrast、负二项 IRLS、经验贝叶斯 dispersion、DS/DD 与局部/全局 BH-FDR |
| **speckle 1.12.0** | speckle (propeller) | cell 级 cluster/sample 计数表（R `table()` C 语言环境字典序层级）、logit（0.5 伪计数）/arcsin-sqrt 变换、两组 limma moderated-t 与多组 ANOVA（classifyTestsF：相关矩阵特征分解 Q 与 F 统计量、df2=dfprior+dfresid 不做 pooled 截断、Inf 卡方极限）、普通/robust eBayes（fitFDist 矩估计、fitFDistRobustly 截尾均值、type-7 Winsor 分位数、128 节点 Gauss–Legendre Winsor 矩二分求根、离群行 df 收缩与累积均值保序）、比例组均值/RR、BH-FDR、normCounts 中位数库大小归一化（log2+缩放先验计数）、estimateBetaParam/estimateBetaParamsFromCounts Beta(-二项) 矩估计 |
| **monocle3** | monocle3 | PCA/UMAP 降维、主图学习、拟时间排序、差异表达、分支点检测 |
| **slingshot 2.21.0** | slingshot | MST 构建、主曲线拟合、拟时间计算、soft membership、协方差缩放距离、start/end 约束、omega forest、拟时间、新数据映射 |
| **velociraptor** | velociraptor | 稳态线性回归（gamma/beta）、EM 动力学模型（alpha/beta/gamma）、velocity 向量、KNN 嵌入投影、根细胞识别 |
| **SCENIC** | SCENIC | GENIE3 TF-target 共表达模块、Regulon 构建（权重剪枝/cisTarget motif 排名剪枝）、AUCell 活性评分、二值化阈值（MeanStd/KMeans2/Median）、细胞状态聚类 |
| **infercnv** | infercnv | 染色体位置排序基因、参考细胞比较、log2FC 有界计算、金字塔权重基因组平滑、每细胞中位数中心化+噪声过滤、CNV 分数+肿瘤细胞预测 |
| **scmap** | scmap | scmap-cluster 质心 Spearman 相关、scmap-cell k 近邻投票、阈值过滤、参考图谱投影 |
| **SingleR 2.15.2** | SingleR | 严格 gene × sample/cell 模型、成对 classic markers、ties-aware Spearman、标签内相关分位数、fine-tuning、delta/MAD 剪枝、cluster 注释 |
| **MAST 1.39.0** | MAST | 严格 feature × cell 模型、任意设计矩阵与 CDR、Bayesian logistic/Gaussian hurdle GLM、嵌套模型 LRT、经验贝叶斯方差收缩、边际 logFC |
| **cyclone** | cyclone | 细胞周期评分、基因对比较、G1/S/G2/M 期相预测 |
| **scater** | scater | QC 指标、细胞/基因过滤、CPM/log-CPM、HVG 检测、PCA 降维 |
| **SCnorm** | SCnorm | 分位数回归、深度依赖偏差校正、基因特异性归一化 |
| **ShortRead** | ShortRead | QA 统计、adapter 修剪、质量修剪、读长过滤、FastQC 报告 |
| **dorothea** | dorothea | Regulon、VIPER 算法、置换检验、Z-score、Top TF |
| **PROGENy** | PROGENy | L2 正则化 Ridge 回归、通路基因集权重矩阵、样本通路活性 |
| **AUCell** | AUCell | AUC 计算、基因排序、min-max 归一化、细胞/基因集评分查询 |
| **singscore** | singscore | 基于排名的单样本基因集评分：上下调基因集分数、中位数中心化排名、标准化分数、置换检验 |
| **Harmony** | Harmony | 快速迭代批量校正：软 k-means 聚类、线性批量校正、收敛性检测、融合度指标、多轮聚类-校正交替 |
| **scMerge** | scMerge | RUV4 单细胞批量校正：稳定表达基因 (SEG) 选择、RUV 去除非期望变异、随机 SVD 因子估计、多批次数据整合 |
| **splatter** | splatter | splat 单细胞计数模拟：gamma 基因基础均值、log-normal 文库大小因子、trended BCV 分散、负二项计数（Poisson-gamma 混合）、分组差异表达（log 空间 DE 因子）、log-normal 批次效应、logistic dropout（log10 均值中点 + 斜率）、pseudotime 路径（路径基因偏移 + 进度调制）、确定性 LCG/Box-Muller/Marsaglia-Tsang RNG 流、SplatParams 参数体系（default/create） |
| **WNN 多模态整合** | Seurat v4 WNN (Hao et al. 2021) | 加权最近邻多模态整合（`wnn.mbt`）：各模态 KNN 图（欧氏 k 近邻 + 高斯核加权 SparseGraph）、细胞级模态权重（跨模态邻域一致性 → 温度软化 + 模态图邻域平滑，w_A+w_B=1 归一化）、联合加权图 J=w_A·A+w_B·B 再对称化、`WnnResult::cluster` 接 leiden 聚类闭环、权重 summary 与归一化校验 |
| **scDblFinder / decontX / celda / milo 等容器接入** | 所有上面模块 | 统一 SingleCellExperiment 不可变写回与跨模块集成 |

### scvi-tools 系列功能

| 功能模块 | 对应 scvi-tools | 核心功能 |
| :--- | :--- | :--- |
| **scvi_distributions** | `scvi.distributions` | 单细胞计数分布族：`NegativeBinomial` / `ZeroInflatedNegativeBinomial`（`zi_logits` 零膨胀）/ `Poisson` / `Bernoulli` / 双组分 `NegativeBinomialMixture` / 多组分 `MixturePoisson`；统一提供 `log_prob` / `mean` / `variance` / `sample`，含 Lanczos `lgamma`、Poisson-Gamma 负二项采样与数值稳定化 |
| **scvi_autograd** | PyTorch autograd | 反向模式自动微分 tape：向量/标量节点、`dense` 仿射层、ReLU/Sigmoid/Softmax、log/exp/square/neg、sum/mean/select、KL 散度、负二项/泊松 NLL；参数矩阵与向量梯度累积、全局梯度范数裁剪 |
| **scvi_optim** | `torch.optim` | SGD、momentum SGD、Adam（含偏差校正/权重衰减），供 SCVI/SCANVI/LinearSCVI 真实训练使用 |
| **scvi 模型训练重写** | `SCVI` / `SCANVI` / `LinearSCVI` | 三个核心模型的 `train` 由随机权重扰动改为 autograd + Adam 端到端训练；修正 encoder/decoder/classifier 权重维度约定；配套测试验证 ELBO 提升与潜变量形状 |
| **scvi_dataloaders** | `scvi.dataloaders` | `AnnDataLoader`（batch/shuffle/epoch 重排）、`DataSplitter`（train/val/test 比例切分）、按标签分层切分、半监督 labeled/unlabeled 划分、masked-gene 批次、`ConcatenateLoader` 多数据集合并 |
| **scvi_model_base** | `scvi.model.base` | 统一模型状态：`n_obs`/`n_vars`/`n_batch`、`is_trained`、train/validation/test 索引、split 合法性校验（越界/重复检测）、summary 与训练前 guard |
| **scvi_data** | `scvi.data` | `setup_anndata`（scVI/scanVI/totalVI 入口）、字段注册与查询、`synthetic_iid` 合成计数数据、`read_10x_multiome` RNA+ATAC 合并、protein 矩阵挂载、`transfer_fields` 元数据迁移 |
| **scvi_train_plans** | `scvi.train` | unsupervised / semi-supervised（交叉熵+熵正则）/ classifier / adversarial 训练方案；通用训练循环与早停（patience/min_delta）、loss 历史与最近窗口 |
| **scvi_settings** | `scvi.settings` / `scvi.utils` | 运行时设置（seed/verbosity/dl_num_workers/num_threads/save_dir）；`DEFAULT_KEYS`、attrdict 键值查询、均匀/分层子采样、时长格式化、分类准确率 |
| **scvi_stereoscope** | `scvi.external.RNAStereoscope` / `SpatialStereoscope` | 从单细胞参考估计细胞类型表达谱，乘法更新反卷积 bulk/空间点得到比例；`predict_expression`、主导细胞类型；提供 RNAStereoscope/SpatialStereoscope 别名接口 |
| **scvi_spatial_stats** | squidpy 风格 | kNN 距离权重矩阵、Moran's I、Geary's C、置换检验 p 值、空间邻域同标签富集与全局标签比例 |
| **scvi_autotune** | `scvi.autotune.ModelTuner` | 无外部依赖的超参搜索：网格搜索（笛卡尔积）、随机搜索、ModelTuner 别名；最优参数/得分/trial 记录与参数提取 |
| **scvi_hub** | `scvi.hub` | 模型卡元数据（名称/版本/描述/URL/license/scvi 与 anndata 版本/维度）、校验、JSON 序列化、键值卡重建、缓存路径与下载 URL、模糊匹配与摘要 |

### 空间转录组

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **nnSVG** | nnSVG | nearest-neighbor Gaussian process、空间变异基因检验、gene-specific length scale、协变量设计、空间方差占比、BH-FDR |
| **Banksy** | Banksy | H0 邻域均值与 H1+方位 harmonic、六类空间核、lambda 联合特征、分组标准化、PCA、多起点 k-means、标签平滑、参数扫描 |
| **Voyager** | Voyager | kNN/distance-band/inverse-distance 空间权重（W/B/C/S 编码）、全局 Moran's I 与 Geary's c、局部 Moran's I (LISA)、局部 Geary's c、Getis-Ord Gi/Gi*、Lee's L、多元局部 Geary、经验变差函数与 spherical/exponential/gaussian 拟合、Moran correlogram |
| **spicyR** | spicyR | 有序细胞类型对 cross-L 曲线、矩形窗口边界校正、图像级共定位统计、precision weights、重复受试者随机截距、条件对比 |
| **lisaClust** | lisaClust | 每细胞多类型 local-K/centered local-L 曲线、Gaussian KDE 强度校正、矩形/凸包窗口、圆盘边界修正、确定性多起点 k-means、silhouette、区域富集 |
| **SpatialDecon** | SpatialDecon | 背景感知加权 log-normal 非负回归、两阶段异常点重拟合、Hessian 不确定度、细胞丰度/比例/计数尺度、cell-type collapse、reverse deconvolution、负探针背景 |
| **BayesSpace** | BayesSpace | t 分布混合模型、马尔可夫随机场 (MRF) 先验、EM 算法、六边形/方形网格邻居 |

### 表观基因组与甲基化

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **minfi** | minfi | Illumina 450K/EPIC DNA 甲基化分析、NOOB/Illumina/分位数/功能归一化、β/M 值计算、DMP/DMR 分析 |
| **illuminaio** | illuminaio | Illumina 原始 `.idat` 文件读取（非加密版本 3，450K/EPIC 甲基化芯片）：magic/version/nFields + 字段目录 `(code,byteOffset)`、nSNPsRead、IlluminaID(int32)、Mean/SD(uint16)、NBeads(uint8)、Barcode/ChipType 变长字符串（7-bit 长度前缀）——minfi 的上游裸数据读取 |
| **missMethyl** | missMethyl | Beta/M 值转换、limma t 检验、BH-FDR、探针-基因映射偏倚校正、GO 富集 |
| **bsseq** | bsseq | 亚硫酸氢盐测序、BSmooth 平滑、DMR 检测、CpG 合并、甲基化率 |
| **methylKit** | methylKit | 亚硫酸氢盐、甲基化胞嘧啶统计、覆盖率过滤/归一化、Fisher 精确检验差异甲基化、BH-FDR、DMR、BED 导出 |
| **methylSeekR** | methylSeekR | 基因组分 tile 计算甲基化水平、UMR/LMR/PMD/FMR 分类、滑窗 PMD 检测、相邻区域合并 |
| **bumphunter** | bumphunter | t 统计量、滑动均值平滑、候选 bump 识别、置换检验 p 值、BH-FDR |
| **ChIPseeker** | ChIPseeker | 峰-TSS 距离、基因组特征分配（Promoter/5'UTR/3'UTR/Exon/Intron/Downstream/Distal Intergenic）、最近基因查找、peakOverlap、Venn/饼图可视化 |
| **DiffBind** | DiffBind | ChIP-seq 差异结合、峰值重叠、共识峰、TMM 归一化、负二项检验、PCA/热图/火山/MA 图 |
| **MACS2 peak_calling** | MACS2 风格 | 滑动窗口扫描、局部 lambda 背景估计、Poisson 显著性（不完全 Gamma）、峰合并、BH-FDR、fold enrichment |
| **csaw** | csaw | ChIP-seq 窗口差异、滑动窗口计数、TMM 归一化、窗口过滤、负二项 GLM 检验、差异区域 |
| **nucleR** | nucleR | 核小体定位、信号平滑、峰值检测、核小体 occupancy 计算、位置比较 |
| **bamsignals** | bamsignals | ChIP-seq 信号提取、计数模式、RPM/RPKM 归一化、染色质状态分析 |
| **ChromVAR** | chromVAR | 染色质变异、TF motif 富集、GC 偏差校正、细胞聚类、变异性分析 |
| **DNAshapeR** | DNAshapeR | 二核苷酸查找表（MGW/Roll/ProT/HelT/EP）、k-mer 滑动窗口、A-tract 窄小沟、GC-rich 宽小沟、反向互补 |
| **HMMcopy** | HMMcopy | GC 偏差校正 LOESS 分箱、Viterbi 解码、高斯发射、前向算法对数似然、片段合并、CN0/CN3 |
| **SGSeq** | SGSeq | 剪接图构建（外显子/连接）、SE/A5SS/A3SS/MXE/RI 五类事件、PSI 量化、STAR SJ 格式解析 |
| **StructuralVariantAnnotation** | StructuralVariantAnnotation | VCF BND 断裂端解析（4 种 ALT 格式）、SV 类型推断（DEL/DUP/INV/INS/TRA/BND）、伴侣配对、基因区域重叠注释 |
| **HiC-DC+** | HiC-DC+ | 负二项 GLM 背景建模（IRLS）、z-score 显著性检验、BH-FDR、方向性指数 TAD、PCA A/B compartment |
| **CNVkit** | CNVkit | CBS（循环二元分割）分割、拷贝数状态判定、log2 比率平滑、断点检测 |
| **DMRcate** | DMRcate | 差异甲基化区域检测、limma 调节 t 统计量、指数空间核 exp(-d/λ)、CpG 聚类成 DMR |

### 基因集 / 通路 / 富集

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **clusterProfiler** | clusterProfiler | 功能富集统一框架、超几何检验、多重检验校正、结果过滤与可视化 |
| **DOSE** | DOSE | Fisher 精确检验（two-sided/greater/less，Haldane-Anscombe 零格修正 OR）、超几何富集检验、BH–FDR / Bonferroni 多重检验校正、fold enrichment、odds ratio、批量疾病本体富集（`enrich_disease_fisher`/`enrich_disease_hyper`）、结果按 adj-p 升序+FE 降序排序、结果访问器与过滤 |
| **GOSemSim** | GOSemSim | GO 语义相似度五种经典算法：Resnik（IC(MICA)）、Lin（2*IC/(IC1+IC2)）、Rel/Schlicker（Lin×(1−exp(−IC))）、Jiang（1−min(1, IC1+IC2−2*IC)）、Wang（纯拓扑 SV 传播，is_a 权重 0.8，topNode SV=0）；基因级 combine：max/avg/rcmax/BMA（rcmax.avg）；GOGraph/GOTermNode DAG 数据结构 |
| **ReactomePA** | ReactomePA | Reactome 通路富集、按顶层术语分组、通路注释查询 |
| **topGO** | topGO | 拓扑 GO 富集（elim/weight01 算法、Fisher 精确检验、GO 图） |
| **enrichplot** | enrichplot | 富集结果可视化：dotplot/barplot/heatmap/cnetplot/enrichment map |
| **fgsea** | fgsea | 快速基因集富集、置换检验、NES/ES、Leading Edge 基因、BH-FDR |
| **rrvgo** | rrvgo | GO 术语语义冗余去重：Wang 语义相似度矩阵、平均连接层次聚类、按相似度阈值切簇、每簇选最低 score 代表、PCoA 2D 可视化坐标 |
| **pgsea** | pgsea | 参数化基因集富集分析：z-score 标准化均值评分、Welch t 检验、不完全 beta 函数 p 值（连分数展开+Lanczos lgamma）、结果排序与 TSV 导出 |
| **pathview** | pathview | KEGG 通路可视化：logFC→RGB 颜色映射（绿→灰→红）、SVG 渲染（node 矩形+边线+标签）、每 node 统计、颜色刻度图例 |
| **polypose** | polypose | 多构象 PDB 结构（NMR 构象集合/altLoc 残基）：构象数据结构、Cα 坐标提取、Kabsch/四元数叠合（复用 quaternion_superimposer）、成对 RMSD 矩阵、构象收敛统计、平均结构 |
| **xms** | xms | XMS 加权位点模体格式解析（>name 头+加权位点行）、计数→PFM→PWM→PSSM 转换管线、信息含量、共识序列、往返序列化；microRNA 结合位点 motif：seed 分类（6mer/7mer-A1/7mer-m8/8mer）、反向互补、PFM 构建 |
| **colorspiral** | colorspiral | HSV 颜色螺旋：色相旋转+明度递减生成等对比度配色、HSV↔RGB 转换、十六进制/rgb() 输出、感知亮度与对比度文字色、SVG 色板渲染、数值→颜色渐变映射 |
| **rrvgo** | rrvgo | GO 术语语义冗余去重：Wang 语义相似度矩阵、平均连接层次聚类、按相似度阈值切簇、每簇选最低 score 代表、PCoA 2D 可视化坐标 |
| **pgsea** | pgsea | 参数化基因集富集分析：z-score 标准化均值评分、Welch t 检验、不完全 beta 函数 p 值（连分数展开+Lanczos lgamma）、结果排序与 TSV 导出 |
| **pathview** | pathview | KEGG 通路可视化：logFC→RGB 颜色映射（绿→灰→红）、SVG 渲染（node 矩形+边线+标签）、每 node 统计、颜色刻度图例 |
| **limma camera** | limma | rankSumTestWithCorrelation 基因内相关秩和检验、cameraPR 预计算统计量竞争性检验、camera.default 经验贝叶斯 moderated-t、VIF 基因间相关估计/截断、Hill t→z 转换、BH-FDR |
| **GSVA** | GSVA | 单样本通路评分（ssGSEA/zscore/PLAGE）、富集分析、置换检验、enrichment map、phenotype correlation、survival analysis |
| **GAGE** | GAGE | fold change、t 检验、BH-FDR 校正、配对检验 |
| **SPIA** | SPIA | 信号通路影响分析、通路图扰动累积、超几何检验、Fisher 合并 p 值 |
| **decoupleR** | decoupleR | WSum/WMean/Norm/ULM/MLM 方法、先验知识网络 (PKN)、调控子活性评分 |
| **GSEABase** | GSEABase | GMT/GMX 格式解析、基因集管理与集合运算 |
| **GOstats** | GOstats | GO 超几何检验富集分析、条件检验（移除子项基因）、log-sum-exp 数值稳定性、lgamma log-choose |
| **goseq** | goseq | GO 长度偏差校正富集分析：Wallenius 非中心超几何分布、PWF 概率加权函数（LOWESS 平滑）、基因长度 DE 偏差校正、BH-FDR |

### 微生物组与免疫

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **phyloseq** | phyloseq | OTU 丰度计算、分类学过滤、相对丰度、稀疏化处理 |
| **dada2** | dada2 | 扩增子序列变异（ASV）推断：序列去重（dereplicate）、误差模型学习（learnErrors/loessErr）、DADA 推断（分区+Poisson 丰度 p 值检验）、双端合并（mergePairs/overlap）、嵌合体检测与去除（isBimera/removeChimeras）、ASV×样本计数矩阵（makeSequenceTable）、朴素贝叶斯 k-mer 分类（assignTaxonomy）、完整流水线（runPipeline） |
| **DECIPHER** | DECIPHER | 生物序列分析工具包：Needleman-Wunsch 仿射间隙全局比对（Gotoh 算法）、序列批量比对（AlignSeqs）、Profile 构建/Profile-Profile 比对（AlignProfiles）、距离矩阵计算、序列同一性聚类（IdClusters/Union-Find）、Neighbor-Joining 系统发育树推断 + Newick 输出、三亲本嵌合体检测（FindChimeras）、共识序列（Consensus）、序列数据库（Seqs2Db/SearchDb）、GC 含量与序列复杂度（Shannon 熵） |
| **microbiome** | microbiome | Alpha 多样性（Shannon/Simpson/Chao1/ACE/Fisher/Pielou）、Beta 多样性（Bray-Curtis/Jaccard/JSD/weighted/unweighted UniFrac）、PCoA、差异丰度（Welch t/Wilcoxon/BH） |
| **skbio alpha** | `skbio.diversity.alpha` | scikit-bio Alpha 多样性指标（vegan 未覆盖部分）：sobs/observed_otus/singles/doubles/osd、dominance/simpson_d/inv_simpson/enspie/berger_parker_d/simpson_e/heip_e/goods_coverage、margalef/menhinick/mcintosh_d/mcintosh_e/brillouin_d/strong、renyi/tsallis/hill 广义熵 |
| **skbio ordination** | `skbio.stats.ordination` / `skbio.stats.distance` | scikit-bio 排序与距离分析：Gower 中心化 `center_distance_matrix`（PCoA 前处理）、对应分析 `ca`（χ² 标准化 + SVD，scaling 1/2 的 sample/feature 坐标 + 特征值 + 解释比例）、冗余分析 `rda`（列中心化 + lstsq 回归 + 拟合值/残差双 SVD，scaling 1/2）、典范对应分析 `cca`（χ² 标准化 + 按行边际加权的 scale + lstsq，scaling 1/2，特征值取奇异值平方）、Mantel 检验 `mantel`（两距离矩阵 Pearson 相关 + 置换 p 值） + 主坐标分析 `pcoa`（Gower 中心化→特征分解，特征值降序/负值置零，样本坐标 = 特征向量 × √特征值）+ `pcoa_biplot`（特征矩阵投影到 PCoA 轴）；基础 helper `e_matrix`（-D²/2）/`f_matrix`（Gower 双中心化）/`scale`/`corr`/`mean_and_std`/`svd_rank` |
| **skbio distance** | `skbio.stats.distance` | scikit-bio 距离矩阵置换检验：ANOSIM（R 统计量，秩变换 + 组内/组间平均秩）、PERMANOVA（pseudo-F，组间/组内平方和分解）、PERMDISP（多元离差，PCoA 主坐标 → 距组质心距离 → 单因素 ANOVA F）、BioEnv（环境变量最优子集：标准化 + 子集欧氏距离 + Spearman 秩相关），p 值用确定性 LCG 置换 |
| **skbio composition** | `skbio.stats.composition` | scikit-bio 成分数据分析（CoDA，Aitchison 单纯形）：`closure`（闭合到和 1）、`multi_replace`（零值乘性替换，δ 默认 (1/D)²）、`perturb`/`perturb_inv`/`power`/`inner`（扰动/逆扰动/幂/内积）、`clr`/`clr_inv`（中心对数比变换，clr_inv 数值稳定 softmax）、`alr`/`alr_inv`（加性对数比，ref_idx 参考分量）、`ilr`/`ilr_inv`（等距对数比，`gram_schmidt_basis` 默认正交基）、`centralize`（按分量几何均值中心化）、`gram_schmidt_basis` |
| **skbio.io / BIOM** | `skbio.io.biom` | BIOM 1.0 (JSON) 表读写：`parse_biom`（dense/sparse 矩阵、observation/sample 元数据）、`BiomTable::to_json`（逆序列化，sparse 三元组 [row,col,val]），附通用 JSON 解析器 `parse_json`/`json_to_string`（`JsonValue` 树） |
| **skbio tree / UniFrac** | `skbio.tree` / `skbio.diversity.beta` | scikit-bio 树与系统发育 β 多样性：`SkbioNode`（带分支长度的有根树，name/length/children + `is_tip`/`tips`）、`skbio_tree_read`（递归 Newick 解析，嵌套/逗号/tip 与内部分支长度）、`skbio_unweighted_unifrac`/`skbio_weighted_unifrac`（**树基** UniFrac：节点计数后序上卷，unweighted = Σ len·XOR / Σ len·OR，weighted = Σ len·abs(Δprop)） |
| **CellChat** | CellChat | 配体-受体互作对数据库、置换检验、互作评分、细胞类型聚合、显著性检验、FDR 校正 |
| **CIBERSORT** | CIBERSORT 风格 | NNLS 非负最小二乘求解细胞类型分数、投影梯度下降、LM22 风格特征矩阵、Pearson 拟合优度+RMSE、分数归一化（Σ=1.0） |
| **MCPcounter** | MCPcounter | 标记基因几何均值表达评分（Becht 2016）、10 种细胞种群默认标记集、对数域稳健计算 |
| **ESTIMATE** | ESTIMATE | ssGSEA-style 富集打分（Yoshihara 2013）、50 基质基因+30 免疫基因特征集、ECDF 跨样本标准化、肿瘤纯度推断（cos 公式） |
| **xCell** | xCell | 单样本 GSEA (ssGSEA) 富集打分、64 种细胞类型默认签名集（T/B/NK/髓系/树突/内皮/成纤维）、自定义签名集支持、按细胞类别汇总 |
| **MutationalPatterns** | MutationalPatterns | 体细胞突变谱、96 通道矩阵、三核苷酸上下文、突变签名拟合 |
| **maftools** | maftools | 癌症基因组学 MAF 解析、突变分类（SNV/Indel）、TMB 计算、突变谱、共现分析、oncoplot |
| **LEfSe** | LEfSe | Kruskal-Wallis 检验、Wilcoxon 秩和检验、LDA 效应量（log10 类均值比）、双阈值过滤 |
| **VDJ 免疫组库** | ImmunARCH / scirpy / Change-O | `vdj.mbt`：V(D)J germline 基因段指认（k-mer 种子对角线比对 + identity 阈值过滤）、IMGT 定义 CDR3 提取（V 区保守 Cys104 → J 区 Phe/Trp118）、productive 判定（框内 + 无终止密码子 + C 起始 F/W 结尾）、克隆型聚类（(cdr3_aa, v_family, j_family) 三元组 + 计数/频率）、多样性（Shannon/Simpson/Gini/clonality/D50）、TCRdist-lite（CDR3 氨基酸全局比对 + IMGT 化学相似组打分） |
| **AIRR TSV** | AIRR MiAIRR / Change-O | `airr.mbt`：AIRR Rearrangement schema 核心列子集读写（sequence_id/locus/v_call/d_call/j_call/cdr3/cdr3_aa/productive/v_identity/j_identity/junction_length）、Immcantation Change-O 语义兼容、vdj.mbt 分析结果交换格式 |

### 可视化

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **pheatmap** | pheatmap | 增强型热图：层次聚类（complete/average/ward）、距离矩阵（euclidean/manhattan/correlation）、行/列注释、颜色方案、聚类间隙 |
| **ComplexHeatmap** | ComplexHeatmap | 行/列聚类、颜色映射、热图注释、多个热图组合、分组拆分 |
| **EnrichedHeatmap** | EnrichedHeatmap | 基因组信号归一化、目标区域窗口化、四种均值模式、行平滑、百分位裁剪、链方向处理 |
| **EnhancedVolcano** | EnhancedVolcano | 差异表达基因分类、ASCII 渲染 |
| **Gviz** | Gviz | 基因组可视化轨道系统（AnnotationTrack/GeneRegionTrack/DataTrack/IdeogramTrack/GenomeAxisTrack/SequenceTrack）、ASCII 渲染、特征查询与区域可视化 |
| **GenomeDiagram** | GenomeDiagram | 数据模型 Track/Feature/Diagram、多种形状、SVG 生成、样式控制、自动标注、重叠检测 |
| **karyoploteR** | karyoploteR | 染色体轨道、数据点、ASCII 渲染、核型可视化 |
| **ggtree** | ggtree | 系统发育树可视化布局（矩形/放射状/无根）、节点坐标映射 |
| **VennDiagram** | VennDiagram | 集合运算、Venn 区域计算、重叠统计、相似度（Jaccard/Dice/Overlap） |
| **seqLogo** | seqLogo | PWM、信息含量 IC、ASCII logo、一致性序列 |
| **graphics / reporting** | Bio.Graphics / ReportingTools | 序列 Logo、比对可视化、文本/表格/图形混合报告 |

### 芯片、预处理与杂项

| 功能模块 | 对应 Bioconductor | 核心功能 |
| :--- | :--- | :--- |
| **GWASTools** | GWASTools | GWAS 质控与关联核心：`gwas_minor_allele_frequency`（次等位基因频率 MAF）、`gwas_missing_call_rate`（缺失检出率）、`gwas_hwe_exact`（Hardy-Weinberg 平衡精确检验，条件精确 p 值，对位 `exactHWE`）、`gwas_chisq_assoc`（等位基因 2×2 病例/对照卡方关联检验，返回 chi2 与双尾渐近 p 值） |
| **affy / gcrma / preprocessCore** | affy / gcrma / preprocessCore | RMA 标准化、背景校正（IdealMM/Express）、GC 校正、分位数归一化；quantile/invariant set/cyclic loess/contrast/percentile shift 归一化、log2 变换组合、归一化质量统计 |
| **affyPLM** | affyPLM | 探针级模型（PLM）IRLS 稳健拟合（Huber/Tukey M-estimator）、探针/芯片效应分离、NUSE/RLE 质控统计 |
| **vsn** | vsn | 方差稳定化归一化 glog 变换、vsn2 |
| **EDASeq** | EDASeq | RNA-seq 探索性分析、GC 含量归一化、基因长度校正 Loess、样本间归一化、RPKM |
| **HTSFilter** | HTSFilter | RNA-seq count 过滤、CPM 归一化、按组最小样本数阈值、keep mask、文库大小 |
| **RUVSeq / sva / ComBat** | RUVSeq / sva | RNA-seq 批次效应去除、log2 转换、RUVg/RUVs；替代变量分析、经验贝叶斯方法、PCA、ComBat/removeBatchEffect |
| **BEclear** | BEclear | 批次效应检测（per-batch 中位数偏差）、受影响块识别、中位数平移校正、BEscore 残余效应评估 |
| **NanoString** | NanoString | nCounter 数字条码：阳性/阴性对照归一化、管家基因归一化、content 归一化、LOQ 过滤、成像 QC、线性度、差异表达 |
| **QFeatures** | QFeatures | 多 assay 层级容器（PSM/peptide/protein）、跨层级特征链接、聚合（sum/mean/median/max）、过滤/归一化/缺失值插补（KNN/mean/zero） |
| **MSnbase / MsCoreUtils / MSstats** | MSnbase / MsCoreUtils / MSstats | Spectrum/Chromatogram/MSnSet、peak 查找、TIC 归一化、MA 平滑、SNIP 基线校正、SNR centroiding、refineCentroids、localMaxima、joinPeaks m/z 匹配、Savitzky-Golay 平滑、KNN 插补、medianPolish 聚合、肽段→蛋白汇总、样本 QC、质谱数据归一化与组间比较 |
| **survival** | survival | Kaplan-Meier 估计器（Greenwood SE）、log-rank 检验、Cox 比例风险（Newton-Raphson + Breslow ties）、卡方 p 值、中位生存期 |
| **VariantAnnotation** | VariantAnnotation | 变异类型检测、编码效应预测、变异汇总 |
| **VariantFiltering** | VariantFiltering | 变异过滤与遗传模式：常染色体显性/隐性、X 连锁、复合杂合子 |
| **Rsubread / featureCounts** | Rsubread/featureCounts | 链特异性（Stranded/Reversed/Unstranded）、重叠长度阈值、最小比对质量、多比对 read 处理（计数/分数计数）、配对末端 fragment 计数、CPM 归一化、多样本矩阵 |
| **ballgown** | ballgown | 转录组水平差异、FPKM、t 检验、基因/转录本结构 |
| **IsoformSwitchAnalyzeR** | IsoformSwitchAnalyzeR | 转录本异构体切换、PSI/DPSI/DIF、功能后果预测 |
| **tximport** | tximport | Salmon quant.sf 解析、转录本→基因级别汇总、低表达过滤、ExpressionSet 转换 |
| **tximeta** | tximeta | 元数据感知定量导入：linkTxome 转录本来源注入（sha/genome/organism/release/source）、coldata 合并、基因级别汇总、验证与元数据导出 |
| **impute** | impute | KNN/mean/median/LOCF/NOCB 缺失值插补 |
| **Hmisc / rstatix** | Hmisc / rstatix | 相关性（Pearson/Spearman）、变量聚类、描述性统计、Somers' d、缺失值插补；T/Wilcoxon/ANOVA/Kruskal-Wallis/Friedman、BH-FDR/Bonferroni |
| **PCAtools / factoextra** | PCAtools / factoextra | scree/biplot/outliers PCA 工具；特征值计算、方差解释率、个体/变量坐标、cos2 质量、贡献度评分、维度描述 |
| **WGCNA** | WGCNA | 加权基因共表达网络、邻接矩阵、TOM 相似度、模块检测 |
| **GENIE3** | GENIE3 | 回归树特征重要性、方差缩减、加权邻接矩阵、对称化网络 |
| **minet** | minet | 互信息基因共表达网络：equalfreq/equalwidth 离散化、四种熵估计（empirical/Miller-Madow/Hausser-Strimmer shrinkage/Schürmann-Grassberger）、MIM 构建、ARACNE 数据处理不等式剪枝、CLR 行/列背景 z-score 校正、MRNET mRMR 前向选择、validate 精度/召回曲线与 AUROC/AUPR/maxF 评分 |
| **genefilter** | genefilter | t/Wilcoxon 检验、方差过滤、CV 过滤、分位数过滤 |
| **mixOmics** | mixOmics | 多组学整合：PLS 回归、稀疏 PLS (sPLS)、DIABLO 多块整合 |
| **ropls** | ropls | NIPALS PCA、PLS1/PLS2 回归与 PLS-DA（dummy 编码、自动成分选择、W*、B、VIP）、OPLS/OPLS-DA（Trygg-Wold 正交滤波、正交 VIP）、k 折交叉验证 R2X/R2Y/Q2、RMSEE、响应置换检验（相似度与经验 p 值） |
| **pcaMethods** | pcaMethods | 缺失值降维：PPCA（概率 PCA，Tipping-Bishop EM）、BPCA（贝叶斯 PCA，Oba 2003 变分 EM + ARD 自动相关确定），产出主成分轴/得分/噪声方差/精度/缺失值插补 |
| **destiny / Rtsne / uwot** | destiny / Rtsne / uwot | 扩散映射（距离矩阵/高斯核/特征分解）；t-SNE（条件概率/梯度下降/Barnes-Hut）；UMAP（kNN/模糊单纯集/SGD/负采样） |
| **GENESIS** | GENESIS | 亲属关系矩阵估计、PCA、遗传距离（欧氏/曼哈顿/IBS）、群体结构 |
| **SNPRelate** | SNPRelate | SNP 遗传关系分析（剂量矩阵输入，-1 缺失）：snpgdsSnpStats 等位基因频率/MAF/缺失率、snpgdsIBDKING KING 稳健亲缘（phi = 0.5 − SumSq/(4·min(N_Aa))）+ IBS0 比例、snpgdsIBDKingHomo k0/k1 IBD 状态、snpgdsIBS/snpgdsDist、snpgdsPCA EIGMIX 协方差特征分解（特征值/方差解释率/载荷）、snpgdsLD 相关系数、snpgdsLDpruning 滑窗贪婪 LD 剪枝（threshold/maf/slide.max.bp） |
| **HilbertCurve** | HilbertCurve | Hilbert 曲线编码/解码、距离计算、基因组线性化、网格映射 |
| **flowCore / openCyto / FlowSOM / diffcyt** | flowCore / openCyto / FlowSOM / diffcyt | FCS 处理、荧光补偿、门控（矩形/多边形/椭球/四象限/mindensity KDD/tailgate/flowClust t 混合 EM/rangeGate）、模板驱动门控流水线；高维流式：FlowSOM 聚类、负二项 GLM DA 检验、经验贝叶斯调节 t 检验 DS、BH-FDR |
| **universalmotif** | universalmotif | Motif 结构、共识序列计算 |
| **motifStack** | motifStack | 模体堆叠聚类：Pearson 距离矩阵、平均链接层次聚类、ASCII logo 渲染、信息含量 IC、堆叠顺序、模体节点遍历 |
| **motifmatchr** | motifmatchr | PWM 模体匹配：PFM→PWM→PSSM 转换、正反向互补扫描、hit/score/count/maxScore 矩阵 |
| **motifbreakR** | motifbreakR | 模体破坏变异预测：SNP + PWM → ref/alt 打分 → delta → gain/loss/neutral 效应分类 |
| **SystemPipeR** | SystemPipeR | 流水线编排、步骤管理、依赖关系、进度追踪 |
| **pqsfinder** | pqsfinder | G-四链体（PQS）检测：G-run 穷举搜索、四分体加分/bulge/错配罚分评分系统、loop 长度惩罚、正负链搜索、非重叠/全重叠（overlapping）导出、deep 搜索逐位置 density 与 maxScores 向量、PQS 序列提取 |
| **DNAcopy** | DNAcopy | 循环二分分割（CBS）拷贝数分割：置换检验显著性（alpha/nperm）、trimmed variance、max 统计量、多染色体独立分割、sdundo 相邻片段合并 |
| **CAGEr** | CAGEr | CAGE 数据 TSS 分析：CTSS 位点数据结构、SimpleTPM/Power-law 归一化、CTSS 聚类（距离阈值内合并相邻 CTSS）、TSS 形状分类（sharp/broad 基于主导 TSS 标签占比）、差异 TSS 使用（log2FC）、基因注释、簇统计摘要 |
| **TFBSTools / PWMEnrich** | TFBSTools + PWMEnrich | 转录因子结合位点分析：JASPAR 矩阵结构、PFM 归一化（伪计数）、PFM→PWM（log-odds）、共识序列、信息含量、序列扫描（正向+反向链）、批量扫描、超几何富集检验（正态近似）、BH-FDR 校正、内置示例 JASPAR 矩阵 |
| **conumee** | conumee | 拷贝数统一接口：CnmProbe/CnmSegment/CnmSample/CnmQC/CnmComparison 结构、从数组构造样本、中位数/MAD 计算、包装 DNAcopy 的 CBS 分段、基因注释（基于重叠）、样本间比较（探针相关性+分段比较）、分段 TSV 导出、ASCII 拷贝数图 |
| **copynumber** | copynumber | 分段常数拟合（PCF）拷贝数分割：runmed 中位数滤波（keep + smoothEnds + Tukey 端点）、MAD 尺度估计、madWins/pcfWins 离群值 Winsorize、exactPcf 精确最小二乘动态规划分段（kmin/gamma 惩罚、MAD 归一化）、multiPCF 多样本联合共享分段（逐样本 MAD 标准化、样本权重、零方差退化单段） |
| **regioneR** | regioneR | 基因组区域置换检验 permTest：randomizeRegions 随机化（保宽度/染色体、避开 mask 掩蔽区）、circularRandomizeRegions 环状平移、numOverlaps/meanDistance 统计、z-score 与经验 p 值（greater/less/two.sided）、可复现种子 |
| **MatrixEQTL** | MatrixEQTL | 快速 eQTL 分析、线性回归 SNP-基因关联、Benjamini-Hochberg FDR 校正、t 统计量、正则化不完全 Beta 函数 p 值 |

---

## 分子动力学与结构分析

对标 MDAnalysis / OpenMM / ProDy 的分子动力学（MD）模拟与结构分析模块族。此前版本已内置 `mdanalysis.mbt` 主分析库、19 个 `mda_*` 扩展分析模块、27 个 `omm_*` OpenMM 风格 MD 引擎模块以及约 80 个结构解析/叠合/二级结构/表面分析模块；本批新增以下内容（`omm_*` 扩展至 40 个模块）。

### 轨迹与拓扑格式（新增）

| 模块 | 对应库 | 功能说明 |
| :--- | :--- | :--- |
| **structure_trr** | MDAnalysis TRRReader/Writer | GROMACS TRR 全精度轨迹（XDR 大端）：多帧读写，坐标/速度/力/盒子/lambda，`trr_read`/`trr_write_frame`、与通用 `Trajectory` 互转 |
| **structure_ncdf** | MDAnalysis NCDFReader/Writer | AMBER NetCDF (CDF-1) 轨迹：NetCDF 维度/属性/变量头解析、记录交错布局，`ncdf_write_amber`/`ncdf_read_amber`（coordinates/time/cell_lengths/cell_angles） |
| **structure_lammps** | MDAnalysis LAMMPS DumpReader | LAMMPS dump 文本解析：正交与 triclinic 盒（xy/xz/yz 倾斜因子）、任意 ATOMS 列布局（id/mol/type/q 等）、`lammps_dump_read` |
| **structure_psf** | MDAnalysis PSFParser | CHARMM/XPLOR/NAMD PSF 拓扑：NATOM（segid/resid/resname/charge/mass）、NBOND/NTHETA/NPHI/NIMPHI/NDON/NACC 流式切组、`psf_parse`/`psf_write` |
| **structure_pqr** | MDAnalysis PQRParser | PQR 结构（拓扑+电荷+半径）：whitespace/固定列双模式解析、`pqr_parse`/`pqr_write`、总电荷与包围盒 |
| **structure_h5md** | H5MD 规范 | H5MD 数据布局对象层（基于内存对象模型）：particles 组（position/velocity/force/box）、step/time 一致性校验 `h5md_validate`、与 `Trajectory` 互转、元数据 JSON 序列化 |

### Universe / AtomGroup 对象模型（新增）

| 模块 | 对应库 | 功能说明 |
| :--- | :--- | :--- |
| **mda_universe** | MDAnalysis Universe | 拓扑+轨迹+当前帧游标的统一对象模型：`universe_from_psf_dcd`（PSF+DCD 经典组合）、`universe_from_pdb_text`（多 MODEL→多帧）、`universe_from_pqr_text`；元素推断（`mda_infer_element`）、元素质量表、蛋白/水/骨架分类 |
| **mda_universe** | MDAnalysis AtomGroup | 选择视图：positions（含 `positions_at` 逐帧）、center_of_geometry/mass、radius_of_gyration、charges/masses、子组再选择 |
| **mda_selection_ext** | MDAnalysis select_atoms | 扩展选择语言：基础关键字（protein/water/backbone/name/resname/chain/element/resid/all/none）之外新增 `segid`/`type`/`bynum`（1-based 编号与区间）/`byres`（残基扩展）/`around`（近邻，正交盒最小镜像 PBC）/`point`（定点邻域）/`prop mass/charge <op> <v>`（属性比较）；递归下降求值，`not` > `and` > `or` 优先级 + 括号分组 |

### 轨迹分析新模块（新增）

| 模块 | 对应库 | 功能说明 |
| :--- | :--- | :--- |
| **mda_guess_bonds** | MDAnalysis guess_bonds | 由坐标几何推断共价键：共价半径表 + 容差判据、正交盒 PBC 最小镜像、邻接表构建 |
| **mda_helanal** | MDAnalysis helix_analysis (HELANAL) | 螺旋轴系综分析：4-Cα 窗口协方差主方向（幂迭代）拟合局部轴，逐帧全局轴弯曲角（bend）、相邻窗口扭转角（twist） |
| **mda_lmi** | MDAnalysis lmi | 线性互信息：等宽直方图联合熵 I(X;Y)、成对信号矩阵、归一化 NMI、边缘熵 |
| **mda_rdf_site** | MDAnalysis InterRDF_s | 位点特异 RDF：逐对 (i,j) 计数与 g(r) 归一化；附 2D 平面 RDF（\|dx\|/\|dy\| 象限折叠直方图，PBC 可选） |
| **mda_dipole** | MDAnalysis dipole moments | 体系偶极矩：μ=Σq·r（e·Å）、轨迹逐帧偶极、Debye 转换（×4.80320425）、模长与多时间原点偶极自相关 C(t) |

### OpenMM 应用层与力场扩展（新增）

| 模块 | 对应库 | 功能说明 |
| :--- | :--- | :--- |
| **omm_modeller** | openmm.app.Modeller | 体系构建与编辑：add_solvent（周期水盒格点填充+最小镜像过滤）、add_hydrogens（价态规则质子化）、center_in_box、delete_water、neutralize（水→反离子替换）、net_charge |
| **omm_simulation** | openmm.app.Simulation | Simulation/State 应用层：OmmState 快照（positions/velocities/box/time/step/能量深拷贝）、minimize→equilibrate→production 工作流、Maxwell-Boltzmann 初速度+质心动量清零、checkpoint 文本序列化 `omm_checkpoint_save/load` |
| **omm_variable_integrator** | VariableVerlet/LangevinIntegrator | 变步长积分器：全步 vs 双半步嵌入误差估计、PI-free 控制器 dt'=0.9dt(tol/err)^(1/3) 带夹紧；Langevin 变体附 Berendsen 式速度重标定 |
| **omm_bridge** | — | omm↔mda 互转桥：OmmSystem↔Universe 双向转换（元素按质量猜测）、完整 AMBER prmtop 解析器 `omm_parse_prmtop_full`（FLAG 分节+固定宽字段+18.2223 电荷换算）、prmtop→Universe/OmmSystem、LJ A/B 系数→σ/ε 组合规则、inpcrd 坐标读取 |
| **omm_xml_ff** | openmm.app.ForceField | XML 力场补全：HarmonicAngleForce/PeriodicTorsionForce（Proper/Improper 多重 Fourier 项）解析、`omm_xml_ff_build_system`（模板匹配→键/角/二面体参数化，OpenMM XML 单位 kJ/mol/nm → kcal/mol/Å 自动转换，元素级类型 fallback） |
| **omm_builtin_ff** | amber99sb | 内置 amber99sb 教学子集力场：20 标准氨基酸残基模板（PRO 环闭合/GLY 双 HA 等特例）、14 种原子类型、键/角/二面角/非键参数（kJ/mol/nm 单位，电荷置零需自定义） |
| **omm_custom_force** | CustomBond/Angle/Torsion/NonbondedForce | 自定义力：表达式以 r/theta/phi 为变量（全局+逐项参数覆盖）、能量精确求值、力经链式法则/有限差分 |
| **omm_pme_fft** | PME (SPME) | 网格化倒易空间 Ewald：radix-2 三维 FFT（位反转+蝶形，三轴步进）、三线性电荷分配、sinc 窗口逆修正、与解析 k 空间求和对拍（<2%）；并修复既有 `omm_erfc`（A&S 7.1.26 系数符号反，erfc(0)≈1e-9 → 1） |
| **omm_mbar** | pymbar | MBAR 多态重加权：对数域自洽迭代（logsumexp 混合归一化+似然平稳条件）、Beutler soft-core LJ/Coulomb 独立 API、λ 调度器（线性+按 ⟨dU/dλ⟩ 积分反插值重平衡） |
| **omm_amd** | aMD / GaMD | 加速分子动力学：Hamelberg boost (E−V)²/(α+E−V) 与 Gaussian 变体 (E−V)²/(α+(E−V)²)、dV'/dV 力缩放、boosted 势能 velocity-Verlet 模拟循环 |
| **omm_hremd** | HREMD | Hamiltonian 副本交换：混合温度/Hamiltonian 的 Metropolis 判据 Δ=βᵢ(Uᵢ(xⱼ)−Uᵢ(xᵢ))+βⱼ(Uⱼ(xᵢ)−Uⱼ(xⱼ))、偶对交换循环、占据簿记与最终构型归属 |
| **omm_lincs** | LINCS | 约束求解器：B M⁻¹ Bᵀ 耦合矩阵高斯消元（部分主元）精确求解+外层再线性化、质量加权 COM 保持投影、位置与速度双投影 |
| **omm_drude** | DrudeForce / DrudeLangevinIntegrator | Drude 振子：核-振子弹簧对、静态极化率 α=q²·332.06371/k、n_inner 子步 velocity-Verlet+相对坐标 OU 恒温（折合质量，不注入质心动量）、核心弱摩擦 |
| **omm_reporter_file** | DCDFile / PDBFile | 落盘报告器：流式 DCD writer（复用 `write_dcd` 编码器，parse 往返校验）、`Simulation::record_dcd` 周期采样、多帧 PDB 文本（MODEL/ENDMDL，%8.3f 坐标格式化） |

### 既有 MD / 结构动力学能力（本批补齐测试覆盖）

| 模块族 | 对应库 | 功能说明 |
| :--- | :--- | :--- |
| `mdanalysis.mbt` | MDAnalysis | 距离阵列、RMSD/RMSF、RDF、MSD、氢键、接触分数、phi/psi 与 BAT 扭角、密度分布、介电、扩散/持久长度、PCA/TICA、准谐熵等 |
| `mda_*`（19 个扩展） | MDAnalysis | 轨迹操作（merge/slice/wrap/unwrap/对齐/B-factor）、构象聚类、空腔检测、HOLE 孔道剖面、脂质序参数、leaflet finder、压力张量、水桥/驻留、盐桥/π 堆积/疏水接触、回转张量、距离矩阵时序/DCCM 等 |
| `flexibility_analysis.mbt` | MDAnalysis rms.RMSF / pca + FEL 惯例 | 轨迹柔性分析三件套（B-factor 之外的柔性信息）：**逐帧真 Kabsch 对齐 RMSF**（修复 mda_rmsf 简化版无旋转偏差 → 逐原子/逐残基聚合 → 柔性段检测 mean+std 连续区段 → RMSF↔B-factor 交叉验证 Pearson/Spearman + 曲线 SVG 柔性段高亮）、**轨迹 PCA**（质心平移+可选旋转对齐 → 3N 协方差 linalg_jacobi → 特征值/方差比/投影轨迹/mode_vectors + cosine content 收敛判据（Hess 2002，>0.5 提示未收敛）+ 逐原子模式 mobility |v|² + PC1-PC2 散点 SVG 时间渐变）、**自由能景观 FEL**（两个集体变量——默认 PC1/PC2 或 Rg/端距等任意逐帧标量 → 2D 直方图 → F=−kBT·ln(P/Pmax)，kBT/kcal/mol/kJ/mol 单位、3×3 高斯平滑可选 → 局部极小 + ΔF 洪泛盆地 → FEL SVG（热图+marching squares 等值线+极小十字标注+色条））；AtomArray CA 级管道 `flex_ca_frames`/`flex_rmsf_traj`/`flex_pca_traj`/`flex_fel_traj`；诚实声明：单 pass fit-to-reference（fit-to-mean 差异 <1%）、3N Jacobi O((3N)³) 建议 ≤150 CA 且未考虑 PBC unwrapping、cosine content 归一化内积形式、直方图粗粒化景观非 KDE/自适应网格、盆地为阈值洪泛非 MEPT、等值线为教学级 marching squares（空洞断开）、筛查/教学级 |
| `omm_*`（40 个模块） | OpenMM | AMBER/CHARMM/GROMACS/Tinker 力场解析、PME 静电（解析 k 空间 + FFT 网格 SPME）、RESPA 多时间步、SHAKE/SETTLE/RATTLE/LINCS 约束、REMD/HREMD 复制交换、伞形采样+WHAM、Metadynamics、SMD/REST2、aMD/GaMD 加速采样、自由能（TI/FEP/BAR/MBAR+soft-core）、隐式溶剂 GB/OBC、恒压器、L-BFGS/最速下降最小化、虚拟位点、Drude 振子、水模型、变步长积分器、Modeller/Simulation/State/checkpoint、XML 力场+内置 amber99sb、自定义力表达式、DCD/PDB 落盘报告器 |
| 结构分析族 | Bio.PDB / Biotite / ProDy | PDB/mmCIF/MMTF/GRO/PDBQT 解析、DSSP、SASA（Shrake-Rupley/NACCESS/Lee-Richards）、四元数/Kabsch 叠合（含共面退化与刚性变换）、鲁棒叠合、CE/TM-score、弹性网络（ANM/GNM/RTB）、系综 PCA、氢键/二硫键/旋转异构体、碱基配对 cis/trans 与供受体/堆叠分类（含 I）、PDB/CIF assembly 笛卡尔展开与副本链重命名/往返/REMARK 350 写回、CCD 核苷酸原子表、PDB 原子命名（含 OXT）、SGraph 序列图/着色图/加权图/ASCII、BLOSUM/PAM E-value 查表、3D 原子/核酸螺旋/CLEPAPS/树状图/质粒图可视化 |

MD 轨迹分析另提供与 MDAnalysis 的 Python 对拍基准：`test/python/mdanalysis_compare.sh`（距离矩阵/RMSD/RMSF/回转半径/质心/二面角等，容差 1e-4）。

结构分析另提供独立 NumPy 对拍基准：`test/python/structure_compare.sh`（RDF、叠合 RMSD、Watson-Crick 碱基配对，容差 1e-4）。

---

## RDKit 化学信息学 API

BioSeqs 的 `rdkit_*` 化学信息学层（RDKit master 官方语义对齐）：既有 30 余个 `rdkit_*` 模块覆盖 SMILES 解析与教学级 canonical（`rdkit.mbt`/`rdkit_canonical.mbt`）、BRICS/RECAP 分解、Butina 聚类、分子指纹（`rdkit_path_fp.mbt`/`rdkit_fp_identifiers.mbt`/`rdkit_vsa.mbt`）、描述符与拓扑指数（`rdkit_topo_indices.mbt`/`rdkit_desc_ext.mbt`）、药物过滤与 PAINS（`rdkit_drug_filters.mbt`/`rdkit_pains.mbt`）、Gasteiger 电荷、QED/SA score、分子标准化、R-group/MMP/反应枚举、3D 构象与叠合等；本批新增以下内容（官方源码核对：rdFMCS.cpp / hashfunctions.cpp + nmmolhash.h + mf.h / catch_tests.cpp / Gobbi_Pharm2D.py + SigFactory.py + Utils.py）：

- **rdFMCS 多分子最大公共子结构** | `Chem.rdFMCS.FindMCS` | `rdkit_fmcs.mbt` 的 `rdkit_find_mcs`：默认 maximize_bonds=true、timeout_steps 步数预算（超时置 canceled 并返回当前最优）、atom_compare="elements"（elements/ring/examples/any 四种）、bond_compare="order"（order/single/any 三种）、ring_matches_ring_only/complete_rings_only 开关；实现为锚点对枚举 + 贪心 BFS 单射扩展（used 双侧封锁）+ Kertész 迭代剥离环判定；返回 RdkitMcsResult（num_atoms/num_bonds/canceled）。教学级声明：贪心搜索不保证全局最优、smartsString 模板串未输出
- **MolHash 分子哈希** | `rdkit.Chem.MolHash` | `rdkit_molhash.mbt` 的 `rdkit_mol_hash`：官方 17 种 HashFunction 实现 14 种——CanonicalSmiles/MolFormula（Hill 体系）/AtomBondCounts/NetCharge/DegreeVector/SmallWorldIndexBR·BRL/ArthorSubstructureOrder/AnonymousGraph/ElementGraph/MurckoScaffold/ExtendedMurcko/Mesomer/RedoxPair/HetAtomTautomer·Protomer；锚值取自官方 catch_tests.cpp（om=C1CCCC(O)C1c1ccnc(OC)c1 → "15,16"/"B16R2L9"/"0,4,9,2"/"000f001001000c000300005f000000"/"C12H17NO2"）。教学级近似：季铵 N 的 MolFormula 推导 1 个 H（官方 15 个）、Canonical 类复用教学级 Morgan 排序（非官方 canonical ranking）、v2 tautomer 与 Regioisomer 未实现
- **Gobbi 2D 药效团指纹** | `rdkit.Chem.Pharm2D` | `rdkit_pharm2d.mbt` 的 `rdkit_gobbi_pharm2d`：官方 Gobbi_Pharm2D.py 默认 signature——8 特征族（AG/AR/BG/HA/HD/LH/RR/X）、距离 bins [(2,3),(3,4),(4,5),(5,6),(6,7),(7,8),(8,100)]、2/3 点组合；bit 布局对齐 SigFactory（start 表 + CountUpTo 组合偏移 × nScaffolds + bin 索引，Python 仲裁 nScaff3=331、乙醇 sigSize=39972、bits=[161,189]）；`rdkit_pharm2d_order_triangle` 移植官方 Utils.py 的 OrderTriangle（含官方 doctest）与 GetPossibleScaffolds 三角不等式剪枝。教学级近似：HA 氢键受体的原子智能化为教学规则
- **MolFragmentToSmiles 子结构 SMILES** | `rdkit.Chem.MolFragmentToSmiles` | `rdkit_canonical.mbt` 的 `rdkit_mol_fragment_to_smiles`：子图诱导规范输出（两端都在子集内的键保留）、越界索引返回 None、空选择返回空串。教学级声明：canonical 排序用项目自有 Morgan 序（氧优先）而非官方 canonical ranking
- **USR/USRCAT 形状描述符** | `rdkit.Chem.rdMolDescriptors`（USRDescriptor.cpp） | `rdkit_usr.mbt` + `rdkit_3d_align.mbt`：官方 USR 12 维（Ballester & Richards 2007——参考点链 centroid → closest-to-centroid → farthest-from-centroid → farthest-from-farthest，每分布 (mean, std, cbrt-skewness) 三矩；本实现此前参考点序列与矩定义均有偏差，本轮按官方源码重写 `rdkit_usr_descriptors`）+ `rdkit_usrcat_descriptors`（官方 USRCAT 60 维 = 12×(4 SMARTS 组+1)：全原子 + hydrophobic/aromatic/acceptor/donor，药效团段复用全分子参考点；返回 atomIds 分组）+ `rdkit_usr_score`（官方 calcUSRScore：1/(1+Σ w_k·mean|Δ|) 曼哈顿差）。测试锚：3 原子直线几何 12 维经独立 Python 逐位仲裁。教学级声明：药效团分组用符号/邻域规则近似官方 SMARTS、原子数 <3 返回 None（官方 raise）
- **rdScaffoldNetwork 骨架网络** | `rdkit.Chem.Scaffolds.rdScaffoldNetwork` | `rdkit_scaffold_network.mbt` 的 `rdkit_create_scaffold_network`/`rdkit_update_scaffold_network`：官方 ScaffoldNetwork.cpp 算法精确复刻——flatten→MurckoDecompose 剪枝（环原子 ∪ 环间最短路径 ∪ 双键相连终端原子，羰基 O 存活）→ Initialize/Generic/GenericBond 边 → 键切断 BFS（内置规则 = 环原子-任意非 dummy 非环单键、[:1] 环原子端为第一产物；异原子切断规则**替换**而非叠加内置规则）→ Fragment/RemoveAttachment 边；counts 逐次遇到 +1、molCounts 按分子触点 +1；官方 testScaffoldNetwork.py 全部数值锚逐位命中（12/13、7/7、9/8→12/13 增量、19/23、5/4、11/10、5/7）。教学级声明：切断规则用异原子元素表替代 reaction SMARTS、generic 芳 dummy 用专用符号区分 Generic/GenericBond、节点串为教学 canonical（同构同串保证去重）
- **Murcko 扩展与 Bemis-Murcko 分解** | `rdkit.Chem.Scaffolds.MurckoScaffold` | `mol_scaffold.mbt` 追加：`murcko_scaffold_smiles`（官方 MurckoScaffoldSmiles 形态，Cc1ccccc1→c1ccccc1 官方 doctest 命中）、`murcko_make_scaffold_generic`（官方 MakeScaffoldGeneric——全原子改 C/键改单/去芳性电荷手性，苯与吡啶均 →C1CCCCC1 官方 doctest 命中）、`bemis_murcko_smiles`（Bemis & Murcko 1996 论文语义 framework + sidechain 分解）。教学级声明：官方 master 已移除 GetBemisMurckoSmiles（连带 ReplaceSidechains），按论文语义实现；教学 SMILES 解析器对环闭合于 bracket 原子（[NH2+]/[nH]）的分子暂不支持，相关官方 doctest 案例未纳入

---

## 已知精度降级与限制

以下为当前实现的有意取舍，规划或对接时需按此评估：

- **平台 IO 限制**：MoonBit 尚无文件系统与进程 API，结构/序列 IO 均为内存字符串解析与写回；BLAST、MAFFT、PyMOL、ChimeraX 等外部工具只提供参数与命令构造，不执行真实调用。
- **RDF**：非 PBC 路径使用 `CellList` 邻域搜索；PBC 使用按盒长/r_max 建格的周期网格（27 邻格、极小盒去重），不再走 O(N²) 双循环。
- **局部密度**：`residue_atom_density` 走 `CellList`；批量 `estimated_voronoi_volumes` 走 `CellList` 逐级扩圈，单原子 `estimated_voronoi_volume` 仍为 O(N) 兼容接口。
- **K-mer 比对**：`KmerAligner` 在窗口面积 ≤ 250000 时保留仿射间隙最优 DP；更大窗口改用带宽为 `8k`（且不小于长度差）的带状 Needleman-Wunsch，使用线性间隙模型，极端长度差异下可能偏离全 DP 最优解。
- **碱基配对**：候选残基对通过网格剪枝，供体/受体按残基预分组；残基内氢键仍是供体×受体原子对枚举，未进一步空间索引。
- **BAM pileup**：`stepper="samtools"` 使用 htslib 默认 0x704 过滤集；`truncate` 仅抑制跨区域边界的 indel 报告，不裁剪 read 本身；BAM 缺失质量（0xff）按 255 处理，不会被 `min_base_quality` 丢弃。
- **索引随机访问**：`BamIndexedFile`/`VcfIndexedFile`/`BcfIndexedFile` 在内存 BGZF 字节上用虚拟偏移 seek，无真实文件句柄；需由调用方提供已解压的 BGZF 数据与索引字节。索引构建由 `BaiIndexBuilder`/`TabixIndexBuilder`/`CsiIndexBuilder` 逐条 `add(record, vo_beg, vo_end)` 增量累积（`build_*_from_bgzf` 复用同一 builder，单遍流式扫描、不物化记录数组），chunks 为真实偏移，BAI/TBI linear 按 16 kb 窗口填首个覆盖记录、CSI loffset 为首 chunk 偏移。
- **`.gzi` FASTA**：`build_gzi_from_bgzf` 为每个数据块生成条目；多流拼接 BGZF（流间含各自 EOF 块）由 `bgzf_blocks`/`BgzfReader` 跨 EOF 继续扫描，`GziFasta` 打开时重建块表，把 `.fai` 的全局解压偏移映射到对应流的虚拟偏移，支持 `fetch`/`fetch_all`。外部 `.gzi` 条目仅做格式校验，映射以实际块表为准。
- **BGZF 压缩**：固定与 dynamic Huffman + greedy LZ77（哈希链深度 64），逐块选 fixed/dynamic/stored 中最小输出；码长受限 15 位（码长表 7 位），depth 超限时频率折半重建。未实现 lazy matching 与迭代最优化，压缩率仍略低于 zlib -9。
- **samtools/bcftools CLI**：`samtools_run`/`bcftools_run` 只解析常用子命令与参数子集，未识别参数被忽略；`samtools mpileup` 已实现 BAQ（默认开启，对齐 samtools 语义；`-B` 关闭）——`hts_realn.mbt` 的 `sam_prob_realn_baq` 按 samtools mpileup 的实际调用路径移植（`sam_prob_realn` 的 `flag=3 = BAQ_APPLY|BAQ_EXTEND`：probaln_glocal 前后向 → 合并连续 M 段 → 段内 prefix/suffix maxima 滑窗 → 应用 `min(qual, bq)`）与 `BamFile::mpileup`/`samtools_mpileup_text` 的 `baq~` 参数（4 个质量消费点替换），完美匹配与单错配 read 的 golden 均与 samtools 1.21 逐字节一致；移植过程中修复 probaln_glocal 后向递推的 `xi_5` 缩放错误（htslib 的 `xi_5 = xi[2]` 取 **renorm 前**的原始值供下一行使用，错行缩放曾使含错配 read 的后向概率崩坏）与 `BamRecord::get_end` 对 0-based pos 0（合法起始）的短路误判——pos 1 read 曾塌缩为单列 pileup）、混合 I/D 相邻时只渲染首个 indel 标记、BAM 缺失质量（0xff）按 255 处理不被 `-Q` 丢弃；`index` 返回原始索引字节而非落盘文件；`samtools sort` 为内存归并排序（非外部归并/临时文件），超大 BAM 仍需完整载入内存。`consensus`/`gtcheck`/`ampliconstats` 已实现内存算法（载荷由 `reference=`/`second=`/`bed=` 传入）：consensus 按 bcftools 1.21 语义实现基因型感知输出（`reference=` 传 FASTA）：默认（有样本列）与 `-H I`/`-I` 相同——GT 等位集合等长（SNV/MNV 逐位）组合为 IUPAC 模糊码（含 1/2 双 ALT 与 1/2/3 三 ALT 的组合），indel 取首个非参考等位；`-H N` 取 GT 第 N 位等位（越界跳过该记录）、`-H R/A` 杂合取 REF/ALT（纯合照常应用）、`-H LR/LA/SR/SA` 取更长/更短等位且等长时分别以 REF/首个非 REF 候选收尾、`-H NpIu` 相位取第 N 等位 + 未相位 IUPAC；无样本列的 VCF 应用每条记录首个 ALT；应用 REF 的记录（`-H R`、等长 tie）不改序列且不消费区间，其余应用消费区间、重叠后记录跳过；REF 与 FASTA 不符时整体报错（对齐 bcftools 退出码 255）；限制为无 REF 等位的多 ALT 杂合（如 1/2）在 `-H R/A` 下取 GT 末位等位（bcftools corner 行为的实测近似）、IUPAC 组合遇非 ACGT 碱基输出 N、haploid GT 按纯合语义处理、apply-all 模式多 ALT SNV 仅应用 ALT1；gtcheck 按 CHROM/POS/REF/ALT 匹配并比较规范化 GT；ampliconstats 输出精简列集（reads/正反链/proper pair/平均深度/覆盖碱基数与比例）。`csq` 已实现（`reference=` 传 FASTA、`annotation=` 传 GFF3 CDS）：两条标注路径——未相位杂合（`0/1`）按单变异评估产出 4 段 BCSQ `cons|gene|tx|p.<变化>`（词表 synonymous_variant/missense_variant/stop_gained/stop_lost/frameshift_variant）；相位基因型（含 `|`）或 `-p a`（未相位 ALT 归单倍型 1）按单倍型分组联合评估，产出 7 段 bcftools BCSQ `cons|gene|tx|protein_coding|strand|<蛋白变化>|<变异列表>`：受影响 codon 相邻（间隔 ≤1 codon）的变异合并（`4A>G+5A>C`）、非首变异记录写 `@POS` 回引用、词表 synonymous/missense/stop_gained/stop_lost/frameshift（in-frame indel 联合加 `&inframe_altering`）、另一单倍型有 stop_gained/frameshift 时后果加 `*` 遮蔽前缀，与 bcftools 1.21 golden 逐段对拍（frameshift/inframe-indel 组的蛋白串受 bcftools 内部 indel 规范化影响未逐字节对拍）；限制为无相位符的纯合（`1/1`）仍走单变异路径（bcftools 会联合）、忽略 GFF phase、biotype 固定 protein_coding、同单倍型重叠变异跳过、`-p` 仅支持 `a`。`samtools view -C`（CRAM 输出）经 `bam_to_cram`+`to_cram_bytes` 写出（保留 BAM TAG；可选 `reference=` 传 FASTA 计算 reference MD5；`compression=Gzip` 对每条记录 body 用标准 gzip 封装，≤65505 字节走 LZ77+fixed/dynamic Huffman 真实压缩、更大回退 stored 块，`parse_cram` 解压；仍为自定义容器、非标准 CRAM 列式流；新增 `parse_cram_v3_header` 解析真实 CRAM 3.x：magic/版本/20 字节 file id，并用 gzip_decompress_member 从 gzip 封装块解出 SAM header；ref 表与列式/slice 因块·slice 框架未解码，完整互读未实现；gzip_decompress_member / deflate_decode_pos 返回消耗字节数）。`bam_to_cram_v3` 写出被 `samtools view -T` 真实读回的标准 CRAM 3.0 列式流（单 reference、按 `records_per_slice~`（默认 10000，对齐 htslib SEQS_PER_SLICE）切分多个 data container（每容器独立 compression header/标签字典/slice）、stored 块 + EXTERNAL 系列）：支持同一 reference 内不同位置/长度/mapq（AP/RL/MQ 走 EXTERNAL itf8）、任意 SAM flag 含 reverse（BF 存完整 flag 的 EXTERNAL 块）、全部 CIGAR 操作 M/=/X/I/D/S/H/N/P（X/I 走 IN 的 BYTE_ARRAY_STOP(NUL)、S 走 SC 的 BYTE_ARRAY_STOP(NUL)、D 走 DL、N 走 RS、H 走 HC、P 走 PD（HC/PD/RS 为 EXTERNAL itf8 系列、按需加入 record map），替换码由 CRAM_SUBST_MATRIX 决定、FP 存 read 内相对上一特征的 delta；注意 CRAM 读端语义会把 X/=/特征合并回 M op（与 samtools 一致，SEQ 逐字节一致）、CIGAR/QUAL 长度与 SEQ 不符会显式拒绝）、辅助 tag 全类型（TD 标签字典 + TL 组合索引 + tag encoding map：Z/H 字符串走 BYTE_ARRAY_STOP(TAB)+EXTERNAL、整型按值域选最小类型 c/C/s/S/i 走 BYTE_ARRAY_LEN(EXTERNAL 长度系列 + EXTERNAL 值系列，规避值字节 0x09 与 TAB stop 相撞)、A/f 走 BYTE_ARRAY_LEN(EXTERNAL len=1/4 + EXTERNAL 值)、B 数组走 BYTE_ARRAY_LEN 且长度与值交错共用同一 EXTERNAL 系列（同 samtools）；当 @RG 字典存在且 RG:Z 为记录最后一个 tag 时，RG:Z 从 tag 集提升到 RG data series（EXTERNAL itf8 的 @RG 字典 id、块 cid=34，逐条记录一值；无 @RG 或 RG:Z 非末位时保持普通 tag 路径，读端从 @RG 字典重建并追加在 aux 末尾）；并注入内部 cF tag 值 3 禁止解码端自动生成 MD/NM、NM/MD 原样保留，samtools 读回与原 SAM 逐字节一致）；EXTERNAL 数据系列块体压缩取 gzip / rANS 4x8 Order-0 / Order-1 中的最小者（gzip method=1 走 `gzip_compress` 真实 LZ77，rANS method=4；都不缩小的块回退 stored——与 htslib cram_compress_block 的取小策略一致；rANS Order-0 支持含 0 字节的 payload（符号 0 按字节序排为表首项，同 htslib 对 PHRED 0 的处理），Order-1 因外层 context 列表以 0 为初始 context 仍拒绝含 0 输入并自动退出竞争；CH/SH 块保持 stored 同 samtools；method=4 块经 samtools 1.21 真实读回逐字节验证；实测 QUAL 场景：'I' 主导流 Order-0 最优、上下文相关的游走流 gzip 最优、Order-1 因 per-context 表开销对 skew 流反而 +25%——三选一按块取最小自动选对；htslib 的 fqzcomp（method=7，QUAL 专用上下文建模压缩器）未实现，其位级上下文编码格式无公开源码可依（htscodecs 子模块不可达），自造格式会破坏 samtools 互读，故 QUAL 压缩率与 htslib 仍有约 5% 差距）；新增 `parse_cram_v3_reference_map` 从文件定义容器的 SAM header（@SQ 行序）解析 ref_seq_id → 参考序列名的映射，可与 data container 的 `ref_seq_id` 关联；新增 `cram_rans_encode_order0`：rANS 4x8 Order-0 编码器（与 `cram_rans_decode` 自编自解往返一致，含触发 renorm 的长输入——renorm 在每次 put 前按频率相关阈值 `f<<19` 进行，put 结果恒落在 `[1<<23, 1<<31)`，与解码端 `while state < 1<<23` 的逐字节恢复一一对应；cum 按符号字节值序累加、与解码端 256 表布局一致（符号 0 同样受支持：按字节序排为表首项，与 htslib 对 PHRED 0 的处理一致）；频率表写出规避 RLE 误触发——相邻符号恰差 1 时插 rle=0 字节）；新增 `cram_rans_encode_order1`：Order-1 编码器（4 个连续 fragment `[j*seg, (j+1)*seg)` 各自维护上下文链——fragment 内前一符号为 context、首符号 context 0、fragment 3 含尾部余数；per-context 频率表按符号值序归一化；put 序为解码端遍历的精确倒序、renorm push 与恢复逐字节对应；同时修复 `cram_rans_decode` Order-1 尾部循环在 out 预填 out_len 下永不执行的缺陷）；限制：BAM 的 :H: tag 经 `sam_to_bam` 被归为 Z 类型（BAM 直读路径保留 H）、QUAL 写出为 CRAM 内部标度（读端还原）、CH/SH 块保持 stored、块压缩 method 解码仅支持 0/1/4（RAW/GZIP/rANS 4x8），2/3/5/6/7/8（BZIP2/LZMA/rANS 4x16/ARITH/FQZ/TOK3）显式报错——fqzcomp 位级上下文编码无公开源码可依，而 `samtools view -O cram,version=3.1` 可生成含 rANS 4x16（method=5，method byte 位域含 STRATA/SIMD 等 flags）与 TOK3（method=8）的真实 3.1 样本，但其位级格式逆向工程量数倍于 4x8，且 3.1 容器/compression header 结构与 3.0 有别（CH 块本身即被 rANS 压缩），完整 3.1 互读需以 htscodecs 源码为前提单独立项、Z tag 值含 TAB 字符受 BYTE_ARRAY_STOP 语义限制（samtools 同款）、record counter 恒写 0（读端仅用于展示）、ref 关联解析不含嵌入式 reference 表（@SQ 的 UR 指外部文件）；`bcftools view -R`（区域文件）不支持，`-i/-e` 仅解析 QUAL 比较与 FILTER 等值/不等值，其他表达式原样保留记录。`samtools merge` 复用 `bam_merge`，`bcftools merge` 使用 `vcf_merge_samples` 合并跨文件样本列（按 chrom/pos/ref/alt 聚合、缺失样本填 `./.`、仅输出 GT）；`samtools coverage`/`bedcov` 按 contig/BED 区间分配深度差分区，超长 contig 受内存限制。`bcftools query -f` 的 `[...]` 按样本展开（样本间以 tab 分隔）、不自动补换行；`samtools reheader` 需要 `header=` 文本载荷（无文件路径形式）。`bcftools concat` 复用现有 `vcf_concat`（merge 后按 chrom/pos 排序，与真实 concat 的纯顺序拼接有差异）；`samtools subsample` 使用 read name 的 FNV-1a 哈希，采样结果确定可复现。`samtools depth -a` 按 contig 全长分配 diff 数组（超长 contig 受内存限制）；`bcftools view -R` 使用 `regions=` 文本载荷（无文件路径形式）。`bcftools annotate` 仅复制指定 INFO 键（VCF 按站点匹配、BED 命中时写第 4 列）；`norm -f` 用 `reference=` 校验 REF 并做左对齐/前后缀修剪规范化（多 ALT 联合规范化，与 bcftools 默认输出一致）；`norm -m` 等位拆分时重映射 GT（非目标等位→0）/AD/PL 等 `Number=R/G/A` 字段与 INFO `Number=A`（AC/AF）取拆分等位值、INFO `Number=R`（AR 等）取 `[REF, ALT]` 子序列，其他 FORMAT/INFO 原样复制（近似 `bcftools -m -any`）；`samtools view -L` 只保留 mapped reads。`bcftools reheader` 只替换 meta/固定表头、保留原 records（样本列按新表头渲染）；`samtools cat` 复用 `bam_merge` 并输出 SAM 文本。；`bcftools call -m`（`pysam_bcf_call.mbt`）以 mpileup 风格 VCF（FORMAT/PL + 可选 AD/QS、INFO/I16/QS）为输入：移除 `<*>`/`<NON_REF>` 未见等位列、GT 取重映射后 Number=G PL 的 argmin、PL/AD/QS 按 R/G 口径等位重映射、AC/AN/DP4 注入（DP4 取 INFO/I16 前 4 值）、INFO/I16 与 INFO/QS 消费后移除；全样本 0/0 时 ALT 折叠为 `.` 且 PL 列丢弃，`-v` 只输出非参考调用位点；限制为 site QUAL 不重算（透传 mpileup 的 0，bcftools 有独立站点质量模型）、MQ 不输出、INFO 键渲染序为内部 Map 序而非 bcftools 原序、GQ 不输出、`-c` 共识调用模式不支持（bcftools 1.21 对无 AU/CU 细分的输入自身段错误）。`samtools mpileup` 输出精简 5 列（chrom/pos/ref/bases/quals），内部分段固定 `min_base_quality=0`。`samtools sort -t` 按 tag 字符串序；`samtools split` 输出 `=== RG:<id> ===` 分节文本；`bcftools convert` 仅保留核心字段（rid/pos/rlen/qual/id/ref/alt/filter），丢弃 INFO/FORMAT/sample。
- **流式读取**：BGZF 输入用 `BamRecordReader`/`VcfRecordReader`/`BcfRecordReader` 逐条产出；未索引的纯字节/文本输入新增 `BamBytesReader`/`VcfTextReader`/`BcfBytesReader`（header 在 open 时解析，记录按需解码，可提前停止而不触碰剩余 payload），`parse_bam`/`parse_vcf`/`parse_bcf` 已改为驱动同一批迭代器；聚合 API 因类型持有 records 数组，调用 `parse_*` 时仍会收集全部记录。`cmd/bench` 已可完整运行，新增 BAM 排序、pileup、索引 fetch、RDF 与 K-mer，以及 BGZF 压缩/解压、BAI/TBI 构建、逐条流式读取、ampliconstats/consensus/gtcheck/csq 基准。
- **筛查级算法**：MHC 结合、ACMG 自动分级、Vina-lite 对接等按上文标注定位为筛查/教学级，不作为临床或生产精度替代。

---

## Others 其他功能与算法

### 序列组装算法

| 算法 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **De Bruijn Graph** | SPAdes / Velvet | k-mer 节点、欧拉路径、序列组装、图简化 |
| **Suffix Array & Suffix Tree** | libdivsufsort | 前缀倍增算法、LCP 数组、模式匹配、最长重复子串 |
| **Overlap-Layout-Consensus** | Celera Assembler / ARACHNE | 重叠检测、哈密顿路径、一致性序列生成 |
| **BWT + FM-index** | Bowtie2 / BWA | 后缀数组、BWT 变换、回溯搜索、精确模式匹配 |
| **Bloom Filter** | Jellyfish / khmer | k-mer 计数、成员查询、误判率估算、近似去重 |

### 机器学习 / 统计算法（独立实现）

| 模块 | 功能说明 |
| :--- | :--- |
| **k-means++** | 距离计算、K-means++ 初始化、轮廓系数评估 |
| **Hidden Markov Model** | 前向/后向算法、Viterbi 解码、Baum-Welch 训练、基因预测 |
| **朴素贝叶斯** | 基于 k-mer 频率的序列分类、Laplace 平滑、top-K 预测 |
| **马尔可夫链** | 1/2/3 阶训练、转移概率矩阵、CpG 岛 log-odds、加权采样生成序列 |
| **逻辑回归** | Newton-Raphson 优化、sigmoid、对数似然收敛、操纵子预测示例 |
| **最大熵分类器** | IIS 改进迭代尺度训练、指示特征函数、softmax 归一化 |
| **神经网络** | 前馈 + 反向传播、sigmoid 激活、学习率/动量、XOR/iris 示例 |
| **遗传算法** | 种群初始化、锦标赛/轮盘赌选择、单点/两点交叉、变异、精英保留、世代统计 |

### 降维 / 可视化算法

| 模块 | 功能说明 |
| :--- | :--- |
| **PCA / factoextra / PCAtools** | SVD 特征分解、方差解释率、个体/变量坐标、cos2、贡献度、scree/biplot/outliers |
| **t-SNE (Rtsne)** | Barnes-Hut 近似、成对距离、条件概率、梯度下降、动量/early exaggeration |
| **UMAP (uwot)** | k 近邻搜索、模糊单纯集、局部模糊集并集、SGD/负采样、min_dist/spread |
| **扩散映射 (destiny)** | 距离矩阵计算、高斯核构建、特征分解、扩散分量 |

---

### SeqKit 工具

| 模块 | 对应命令 | 功能说明 |
| :--- | :--- | :--- |
| **seqkit stats** | `seqkit stats -a` | FASTA/FASTQ 序列统计：num_seqs/sum_len/min/avg/max_len、Q1/Q2/Q3 四分位长度、N50/L50、sum_gap、GC(%)、sum_n，FASTQ 额外 Q20(%)/Q30(%)/AvgQual（误差概率对数的 -10·log10） |
| **seqkit seq** | `seqkit seq -r/-p/-g` | 纯文本序列转换：`seqkit_reverse`、`seqkit_complement`（IUPAC 互补表，大小写保留、未知字符透传）、`seqkit_reverse_complement`、`seqkit_remove_gaps`（`-`/空格/tab/`.`） |
| **seqkit fq2fa / fx2tab / tab2fx** | 格式转换 | `seqkit_fq2fa`（FASTQ→FASTA，即 `write_fasta` 去质量）、`seqkit_fx2tab`（FASTA/FASTQ→`id \t seq [\t qual]` 表格）、`seqkit_tab2fx`（表格→FASTA/FASTQ，2 列 FASTA / 3 列 FASTQ） |
| **seqkit head / range / grep** | 子集与筛选 | `seqkit_head`（前 N）、`seqkit_range`（1-based 闭区间）、`seqkit_grep`（按完整 header 子串匹配，可 invert） |
| **seqkit sort / rename** | 排序与重命名 | `seqkit_sort_length`（按长度，可降序）、`seqkit_sort_name`（按 id）、`seqkit_renumber`（ID 重编为 1..N） |
| **seqkit dup / rmdup / common** | 去重与交集 | `seqkit_duplicate`（复制 N 次）、`seqkit_rmdup`（按序列去重保留首个）、`seqkit_common`（按完整 header 求交集） |
| **seqkit faidx / subseq** | 索引与抽子序列 | `seqkit_faidx`（建 `.fai` 索引，即 `write_fai(build_fai)`）、`seqkit_subseq`（`-r start:end` 1-based 闭区间抽子序列，接 `Fasta`） |
| **seqkit sliding / translate** | 滑窗与翻译 | `seqkit_sliding`（`-W` 窗口 `-s` 步长，非贪心，丢弃末尾不足窗）、`seqkit_translate`（DNA/RNA→蛋白，`-f` 正向 frame 1/2/3，复用 `Seq::translate`） |
| **seqkit mutate** | 突变编辑 | `seqkit_mutate_point`（`-p pos:base` 点突变）、`seqkit_mutate_delete`（`-d start:end` 删除）、`seqkit_mutate_insert`（`-i pos:seq` 插入） |
| **seqkit shuffle / sample** | 随机化 | `seqkit_shuffle`（LCG Fisher–Yates 确定性洗牌）、`seqkit_sample`（`-n N` 抽样） |

### scikit-allel 群体遗传统计

| 模块 | 对应函数 | 功能说明 |
| :--- | :--- | :--- |
| **VCF→数组桥接** | `skallel_vcf_genotypes` / `_parse_gt` | VCF GT 字段 → 基因型矩阵 (variants×samples×ploidy，缺失 −1) |
| **基因型→剂量/单倍型/计数** | `skallel_gt_to_n_alt` / `_to_haplotypes` / `_count_alleles` / `_count_alleles_subpop` | 基因型 → 0/1/2 剂量 gn、单倍型 h、等位基因计数 ac（供 LD/PCA/iHS/nSL/Fst 消费） |
| **Hudson Fst** | `skallel_hudson_fst` / `_block` | Hudson (1992)/Bhatia 法 Fst：`num = Dxy−(π1+π2)/2`、`den = Dxy`，逐位点与区块估计 |
| **Weir-Cockerham Fst** | `skallel_weir_cockerham_fst` / `_variant` / `_block` | Weir & Cockerham (1984) 方差分量分解（a/b/c），Fst=Σa/(Σa+Σb+Σc)，逐变异逐等位 + 区块估计 |
| **π / Dxy** | `skallel_mean_pairwise_difference` / `_between` | 群体内平均成对差异（π）与群体间（Dxy），任意等位基因数 |
| **LD (Rogers–Huff r)** | `skallel_rogers_huff_r` | 基因型剂量矩阵成对 Pearson 相关系数（压缩上三角），缺失成对排除 |
| **PCA (Patterson)** | `skallel_pca` | 双等位基因剂量 Patterson 标定 → gram 矩阵 → Lanczos top-k 特征分解，输出样本坐标 + 方差解释率 |
| **Patterson F2/F3/D** | `skallel_patterson_f2` / `_f3` / `_d` / `_d_average`、`skallel_h_hat` | Patterson (2012) 无偏估计：ĥ 杂合度、F2 枝长、F3 混合检验（T/B）、四群体 D（ABBA-BABA），逐变异 + 平均 |
| **Patterson Fst** | `skallel_patterson_fst` | Patterson (2012) Fst：`num=F2(A,B)`、`den=num+ĥ(A)+ĥ(B)`，Fst=Σnum/Σden |
| **位点频谱 SFS** | `skallel_sfs` / `_folded` / `_scaled` / `_folded_scaled` | 展开谱（派生等位基因计数 bincount）、折叠谱（次要等位频率）、缩放谱（k 或 k(n−k)/n 加权） |
| **联合 SFS** | `skallel_joint_sfs` / `_folded` | 两群体联合频谱（(i,j) 元 = i/j 等位基因数的变异数），展开与折叠 |
| **折叠转换** | `skallel_fold_sfs` / `_fold_joint_sfs` | 展开谱 → 折叠谱：`s[k]+s[n−k]`，含二维四象限折叠 |
| **Hardy–Weinberg** | `skallel_heterozygosity_observed` / `_expected` / `skallel_inbreeding_coefficient` | 数组粒度：每变异观测杂合度（n_het/n_called）、期望杂合度（1−Σaf^ploidy）、近交系数 F=1−Ho/He |
| **Garud H** | `skallel_garud_h`、`skallel_haplotype_diversity` | 单倍型阵列：单倍型多样性 + 软扫荡 H1/H12/H123/H2-H1 统计量 |
| **EHH / iHH** | `skallel_ehh_decay`、`skallel_ihh_scan` | 扩展单倍型纯合度（EHH 衰减）与整合单倍型纯合度（iHH，共享后缀长度扫描 + 梯形积分） |
| **iHS / nSL** | `skallel_ihs`、`skallel_nsl` | 整合单倍型分数（ref/alt iHH 比值对数）与按长度分离位点数（nSL），双向扫描汇总 |
| **标准化** | `skallel_standardize`、`skallel_standardize_by_allele_count` | z-score 标准化 + 按 alternate 等位基因计数分档标准化（`make_similar_sized_bins` 相似规模分档） |
| **XPEHH / XPNSL** | `skallel_xpehh`、`skallel_xpnsl` | 跨群体 EHH/nSL：两群体全样本 iHH/nSL 比值对数（复用 `ihh_scan`/`nsl_scan`） |
| **PBS** | `skallel_pbs` | 三群体群体分支统计：逐窗口 Hudson Fst → `(t12+t13−t23)/2`，可归一化（PBSn1） |
| **窗口化 Tajima D** | `skallel_windowed_tajima_d`、`skallel_index_windows` | 索引窗口封装，复用 `popgen_tajima_d` 逐窗口计算 |

### DendroPy 系统发育树统计

| 模块 | 对应函数 | 功能说明 |
| :--- | :--- | :--- |
| **树平衡度量** | `dendropy_colless` / `_sackin` / `_n_bar` / `_b1` | Colless 不平衡指数、Sackin 指数、N̄ 平均祖先数、B1 统计量（操作 `phylo.Clade`） |
| **树高** | `dendropy_tree_height` | 根到叶最大枝长和 |
| **RF 距离** | `dendropy_symmetric_difference` | 无加权 Robinson–Foulds 对称差（非平凡分裂集合之差） |
| **加权 RF 距离** | `dendropy_weighted_robinson_foulds` | 边加权 Robinson–Foulds：所有分裂枝长差的绝对值之和（缺失分裂计其枝长） |
| **patristic 距离/矩阵** | `dendropy_patristic_distance` / `_matrix` | 成对树路径枝长和（经 LCA），全成对距离矩阵 |
| **Pybus–Harvey γ** | `dendropy_pybus_harvey_gamma` | 多样化速率恒定性检验（超度量树节点年龄等待时间） |
| **一致树（sumtrees）** | `phylo_consensus`（已有） | 严格/多数/half 一致树见 `build_*_consensus`，此为 Bio.Phylo.Consensus 端口，与 DendroPy 的 sumtrees 功能对等 |

### gffutils 注释操作

| 模块 | 对应函数 | 功能说明 |
| :--- | :--- | :--- |
| **区间谓词** | `gffutils_overlaps` / `_contains` / `_within` / `_intersects` / `_distance` | GFFFeature 重叠/包含/被包含/相交/距离（1-based 闭区间） |
| **父子遍历** | `gffutils_children` / `_parents` / `_all_children` / `_all_parents` | 通用 ID/Parent 双向索引，及传递闭包（不硬编码 gene→mRNA→exon） |
| **合并** | `gffutils_merge` | 同 seqid+类型+链、`start<=end+min_dist` 合并；合并项得新 ID（`<type>_<N>`）+ 保留首项属性 + 逗号合并 source |
| **GFF→BED** | `gffutils_to_bed` / `_record_to_bed` | GFFFeature→BED 行（1-based 闭区间 → 0-based 半开区间坐标换算） |

### 数据模型与工具链（第二、三阶段）

| 模块 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **cooler 接触矩阵** | cooler / HiGlass 生态 | `cooler.mbt`：Hi-C 接触矩阵内存数据模型（bin 网格/像素聚合/ICE 平衡/多分辨率粗化 mcool/HiCDC 衔接），持久化 JSON（生态无 HDF5），CSV/JSON 导入导出互操作 |
| **parquet 列存** | Apache parquet | `parquet.mbt`：列式存储内存模型与读取语义（行组/列块/统计元数据、min-max 谓词下推跳行组 `groups_skipped` 可断言、投影下推、字典编码、JSON 往返） |
| **bppar 并行调度** | BiocParallel（语义层） | `bppar.mbt`：无原生线程下的确定性并行语义——LPT 贪心负载均衡调度、DAG 依赖调度（就绪集 + 关键路径时间线）、fail-fast/carry-on 错误传播（skipped 任务不占负载与时间线）、并行可复现 RNG 子流（SplitMix64 黄金比例乘子跳跃） |
| **MHC 结合预测** | netMHCpan 锚规则（筛查级） | `mhc.mbt`：MHC-I/II 教科书级等位基因锚定残基规则（P2/P9 等锚位置偏好）半定量打分、新抗原候选筛查；明确定位筛查工具而非 netMHCpan 精度替代（其神经网络权重未公开） |
| **HLA 分型(NGS 读取水平)** | OptiType / HLA*PRG | `hla_typing.mbt`：基于 NGS 读取的 HLA 基因座高分辨率分型，构建 IPD-IMGT/HLA 经典等位基因 exon 2 参考序列数据库，通过读取-参考逐碱基比对确定样本携带的 HLA 等位基因，输出 GL String 格式结果；数据不出本机 |
| **SV 长读长检测** | Sniffles / cuteSV / pbsv | `sv_caller.mbt`：长读长 SV 检出双路径——CIGAR 路径由 D/I/N 操作提取 DEL/INS 候选并按位置聚合支持读数；SA tag 路径解析补充比对片段判定 DUP(倒挂)/INV(异链)/BND(跨染色体)；支持深度归一化置信度(support/total)、最小支持数过滤与得分排序；数据不出本机 |
| **GATK-lite 变异检出** | GATK HaplotypeCaller | `gatk_lite.mbt`：逐位点 pileup + 二倍体 genotype likelihood（GQ=−10·log10 P(non-best)）、active region 错配密度窗口 + 多数投票共识组装 haplotype、SNP/插入/缺失等位重分摊、VCF 4.2 输出与 parse_vcf 闭环 |
| **MultiQC-lite 聚合报告** | MultiQC | `multiqc_lite.mbt`：模块化采集（MultiqcModule 样本→指标键值）、样本×指标矩阵仪表盘（方向感知最优/最差单元格着色）、单页 HTML（CSS 内嵌）/JSON/Markdown 三输出、内置 fqqc/kallisto-lite/gatk-lite 采集器 |
| **minimap-lite 长读比对** | minimap2（map-ont/map-pb/map-sr） | `minimap.mbt`：minimizer 提取（窗口最小 k-mer hash）→ 参考索引 → 种子查找 → 链化 DP（gap/skip 约束）→ banded Smith-Waterman 基级比对、三种预设参数 |
| **medaka-lite 长读变异** | medaka（高错误率共识） | `medaka_lite.mbt`：ONT ~10% 一致性错误模型、逐位点多数投票 + 长读自适应基因型似然、active region 扫描 + indel 事件多数投票、与 minimap map-ont 组合"长读比对→变异检出"本地闭环、复用 GatkVariant/VCF 栈 |

### 基因组工程与高级分析（第四阶段 F1-F7）

| 模块 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **CRISPR gRNA 设计器** | CRISPOR / CHOPCHOP / Doench 2016 | `crispr.mbt`：SpCas9(NGG)/SpG(SGG)/Cas12a(TTTV) 三种 PAM 双链扫描（反向互补侧 CCN）、on-target Rule Set 2 简化打分（位置依赖碱基系数 + GC 区间 + 均聚物/TTTT 终止信号惩罚）、FM-index 全基因组 ≤3 错配脱靶评估（MIT 风格位点得分聚合为 guide 特异性分）、`crispr_design_guides` 候选 JSON 输出按总分降序 |
| **GWAS 可视化** | qqman / CMplot | `gwas_plot.mbt`：Manhattan（染色体交替着色散点、全基因组显著/suggestive 双线）、QQ plot（观测 vs 期望 -log10 p 分位数配对 + 置信带）、λGC 膨胀因子（χ²median/0.4549）与解读文案、内嵌 SVG 渲染（`gwas_manhattan_svg`/`gwas_qq_svg`）输出独立可打开 .svg |
| **融合基因 caller** | STAR-Fusion / Arriba | `fusion.mbt`：SAM SA 标签 split-read 断点提取（pos + CIGAR M/D 段和近似断点）、(chromA, chromB) 有序对内断点邻近聚类（bp 容差）、支持读数阈值候选判定、同链 read-through 过滤、`fusion_write_tsv`/`fusion_write_bedpe` 输出与 bedpe.mbt 闭环 |
| **FBA 代谢通量平衡** | cobrapy (cobra-lite) | `fba_lite.mbt`：化学计量模型（S 矩阵 + 反应上下界）、稳态约束 S·v=0 下最大化 biomass、两阶段单纯形 LP 求解（Bland 规则防循环、双向反应 v=base+x⁺−x⁻ 非负拆分）、`fba_knockout`/`fba_knockout_screen` 基因敲除表型筛查、模型 JSON 交换格式 IO |
| **COBRApy 对象模型 v2** | cobrapy core（Model/Reaction/Metabolite/Gene） | `cobra3_core.mbt`：Metabolite（formula/charge/compartment/annotation）、Gene、结构化 GPR（And/Or/Gene 的解析/求值/化简/敲除语义）、Reaction（Map 计量/subsystem/annotation）、Model（by-id 索引、增删、快照撤销、medium、质量平衡、与 `fba_lite` 互转——`cobra3_from_fba_model_with_gpr` 经 GPR sidecar 往返保留 AND/嵌套结构，sidecar 缺失回退单层 OR） |
| **精确对偶 LP / MILP / QP** | cobrapy + optlang（GLPK/Gurobi 接口语义） | `cobra3_solver.mbt`：两阶段单纯形（Phase-1 人工基清理 + Bland 规则）返回**精确对偶** shadow price/reduced cost；分支定界 MILP；增广拉格朗日 + 坐标下降 QP（MOMA L2） |
| **通量分析与设计** | cobrapy `flux_analysis` | `cobra3_flux.mbt` / `cobra3_design.mbt`：FBA/pFBA/FVA（`fraction_of_optimum` 真正生效）/GPR 布尔敲除/linear+quadratic MOMA/ROOM（MILP）/geometric FBA（QP）、gapfill（MILP 最小补反应）/minimal_medium（MILP 最小开放交换）/production envelope/MCS-lite/通量采样（hit-and-run）+ sample_flux + R-hat/Geweke/ESS/FastCC/loopless-lite；MCS MILP 对偶/Farkas 双证书的 big_m 触顶迭代放大（各轮取最小基数最优、size 持平即停）；官方 OptGP 采样器对齐 `cobra3_optgp_sample`（FVA warmup 点集 + 冗余方向去除 + artificial centering 增量更新 + thinning 间隔 + 越界/卡住重置）与 `cobra3_sample_validate`（官方 v/l/u/e 校验码） |
| **FBC v2 / JSON / YAML / TSV IO** | cobrapy `io.sbml` / `io.json` / `io.yaml` | `cobra3_sbml.mbt` / `cobra3_json.mbt`：SBML L3V2 + FBC v2（fluxBounds、geneProduct、GPR、objective、化学式/电荷）读写；模型 JSON/YAML/TSV 往返；JSON 递归解析器 |
| **模型分析与生态扩展** | cobrapy `analysis` + iMAT/GIMME/CORDA/OptKnock 生态 | `cobra3_analysis.mbt` / `cobra3_eco.mbt` / `cobra3_efm_dd.mbt`：通量耦合（fully/partial/directional）、相平面、模型/反应/代谢物摘要、敏感性、模型差异；EFM 枚举（基子集启发式 + `cobra3_elementary_flux_modes_dd` DD 极射线精确枚举：Fukuda-Prodon 双描述法逐行切割 + 组合邻接检验，对齐 efmtool 的方向锥语义）、iMAT、GIMME、CORDA-lite、GrowMatch-lite、OptKnock-lite（枚举 + 单层 MILP）、OptCouple（单层 MILP + `cobra3_optcouple_strict` 生长最优面严格判定）、群落 FBA、热力学约束 FBA |
| **3D 基因组建模** | ShRec3D / 3DMax | `genome3d.mbt`：Hi-C 接触矩阵倒数变换距离（d=1/contact，零接触取 d_max）、经典 MDS（距离平方双中心化 B=−0.5·J·D²·J + Jacobi 特征分解取前 3 维 X=V·Λ^0.5）、应力质量评估（恢复距离与目标距离 Pearson 相关）、`Genome3dModel::to_pdb` ATOM 记录输出与结构栈（tm_score/cealign/dssp）闭环 |

### 单细胞 / NGS 预处理进阶（第五阶段 G1-G6）

| 模块 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **UMI 分子标签处理** | umi_tools / fgbio | `umi.mbt`：从 read header 提取 UMI（下划线后缀、# 分隔、Illumina 冒号、竖线分隔四种约定，忽略 description）、5' 端 UMI 碱基同步剪除序列与 Phred 质量、按 (UMI, chrom, pos, strand) 分组为 read family、directional 纠错（同 locus 内编辑距离 <=1 的低频 UMI 并入高频代表）、质量加权逐位多数投票共识（平票固定顺序、结果可复现）、family 统计与 JSON 输出 |
| **密码子优化器** | DNAchisel / codon-optimization | `codon_optimizer.mbt`：蛋白序列按 NCBI 密码子表反向翻译；同义密码子按宿主 CAI 权重加权，稀疏 DP 在保证 motif/均聚物/CpG（含跨密码子边界）局部合法的前提下最小化 -ln(权重)；支持常用限制酶位点自动加入禁止列表（复用 `bio_restriction` 1088 酶库，IUPAC 正反链匹配）、全序列 GC 区间局部修复（修复过程同样保持 motif/均聚物/CpG 约束）、终止密码子与 X 残基处理；输出 GC/CAI/最长均聚物/禁止 motif 命中报告 |
| **本地读段模拟器** | wgsim / ART | `read_simulator.mbt`：参考序列生成单端/双端 FASTQ；目标覆盖度、读长、插入片段正态分布、逐碱基 Phred 质量模型（3' 端衰减 + 噪声）、碱基错误与 SNP/indel 变异注入、adapter 3' 污染；同种子输出完全可复现，便于与 BWA-lite/minimap-lite/GATK-lite 做端到端闭环验证 |
| **变异检出基准评估** | vcfeval / hap.py | `variant_benchmark.mbt`：VCF 记录归一化（拆分多等位 + 去除 REF/ALT 公共前后缀并修正坐标）、(chrom, pos, ref, alt) 键匹配，输出总体与按变异类型（SNP/Indel/MNV）的 TP/FP/FN、Precision/Recall/F1、基因型 alt 剂量不一致计数；支持 pass_only 过滤、按 QUAL 阈值生成 PR 曲线数据点与 JSON 报告 |
| **TreeTime-lite 分子钟** | TreeTime | `phylo_clock.mbt`：root-to-tip 最小二乘回归（替换速率/根日期/R²/逐叶残差）、按速率换算的时间树节点日期、Jukes-Cantor + Felsenstein 剪枝逐位点边际后验、节点共识序列与置信度、JSON 输出 |
| **Kraken/Bracken-lite 宏基因组丰度** | Kraken 2 / Bracken | `kraken_lite.mbt`：参考基因组去重规范 k-mer 建库（正链与反向互补取字典序较小者，索引与链方向无关）并标注多基因组命中 k-mer 的最小共同祖先(LCA)、读段沿分类树选择累计支持度最高路径分类、Kraken 风格属/种级累计计数报告、Bracken 风格按子树 k-mer 支持度将属级读段重分摊到种、JSON/TSV 输出 |

### 变异定相与基因型质控（第七阶段 H1-H6）

| 模块 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **读段定相(read-backed phasing)** | WhatsHap / SHAPEIT | `phase_lite.mbt`：按 CIGAR 将读段碱基投影到参考坐标，用跨多个杂合 SNP 的读段构建"同相/反相"异或约束图，BFS 传播相位并输出 phased GT、单倍型块编号与读段冲突率；支持 soft clip/插入/缺失的坐标投影，无读段支持的位点保持原 GT，JSON/TSV 输出 |
| **组装图简化与共识抛光** | Bandage / racon | `assembly_graph.mbt`：GFA 图简化（containment 坍缩、短死端 tip 迭代裁剪、简单 bubble 检测并按分支支持度/长度解析）与 racon-lite 参考导向共识抛光（k-mer 锚定读段到参考坐标、半全局比对、逐位点多数投票采纳替换/删除/插入；非 ACGT 读段碱基（如 N）不投票、参考 N 位点保守保留），附简化统计与抛光结果 JSON 输出 |
| **宏基因组定量增强** | Kraken 2 (minimizer) / Bracken | `kraken_lite.mbt` 增强：minimizer 窗口建库（每个连续 k-mer 窗口只保留散列最小的规范 k-mer，显著压缩数据库体积）、数据库 JSON 序列化/还原、Kraken 风格 HTML/SVG 丰度报告、`multiqc_collect_kraken` 采集器接入 MultiQC 聚合报告 |
| **gVCF 联合基因分型** | GATK GenomicsDBImport / GenotypeGVCFs | `gvcf.mbt`：单样本 gVCF 参考块表示（变异记录 + END 压缩的纯合参考块）、多样本合并（变异位点并集，各样本 GT/PL 等位索引按其原 ALT 顺序重映射到合并后 ALT 顺序，等位数一致时 PL 双射重排、否则按 VCF 规范置缺失；未被变异覆盖但落在参考块内的样本判为 0/0）、联合基因分型（按各样本 PL 重选最优 GT 并重算 GQ，支持多等位 PL 布局）、多样本 VCF 4.2 输出与 JSON 往返 |
| **家系与基因型一致性 QC** | PLINK --mendel / GATK CalculateGenotypePosteriors | `pedigree_qc.mbt`：.fam 家谱解析与核心家系提取（含编号唯一/父母引用校验）、逐位点孟德尔错误检测、样本间基因型一致性统计、ROH 纯合区段检测（最大间隔/最小标记数）、JSON 汇总；与 `snprelate.mbt` 的 KING 亲缘分析互补 |
| **GWAS 回归关联闭环** | PLINK --glm / GAPIT | `gwas_regression.mbt`：逐变异位点逻辑/线性回归（GLM IRLS + Wald 检验）估算效应量与 p 值、PCA 群体分层协变量（复用 `skallel_pca`）、λGC 与全基因组显著位点汇总、结果 TSV/JSON 导出，并直接衔接 `gwas_plot.mbt` 的 Manhattan/QQ 数据层与 SVG |

### 肿瘤与体细胞分析（第八阶段 I1-I6）

| 模块 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **体细胞变异检出(tumor-normal somatic caller)** | GATK Mutect2 / Strelka2 | `mutect_lite.mbt`：Mutect2 风格 LOD 统计框架——tumor/normal 双 pileup（复用 `gatk_pileup_site`）、tumor log10 odds（二项式 MLE 备择 vs 测序错误原假设，lgamma 对数域）、normal LOD germline 过滤、人群 AF 过滤（gnomAD 风格 pop_af 表，panel of normals 语义）、SNV/插入/缺失候选与 SNV 优先伪插入清洗、TMB 每兆碱基密度汇总、somatic VCF 4.2 双样本列输出（TLOD/NLOD INFO）、PASS SNV 衔接 `mutational_patterns.mbt` 的 96 通道突变签名分析；简化逐位点推断的已知局限（插入读段下游移位伪影，Mutect2 以局部组装解决）在文档与 demo 中明示 |
| **BAM 比对后处理(fixmate/markdup/BQSR)** | samtools fixmate / Picard MarkDuplicates / GATK BQSR | `bam_postprocess.mbt`：SAM 文本到内存 BamFile 的 `sam_to_bam` 桥（SQ 参考索引、坐标/qual/tag 类型转换、htslib reg2bin）；`bam_fixmate` 互填 mate 坐标、镜像 mate flag（0x8/0x20）、按外坐标跨度重算 TLEN（左端正右端负）；`bam_markdup_paired` Picard 语义配对 5'-coordinate mate-key 分组（qname 索引定位 first/second，不依赖输入排序）、组内保留双端 mapq 之和最高、光学重复 qname 坐标切比雪夫距离判别；`bam_bqsr` 两遍碱基质量重校正（(quality × 三碱基上下文) covariate 表经验错误率、known-sites 坐标豁免、emp = -10log10((err+1)/(obs+1)) 夹逼 [2,40] 重写质量），附统计与 JSON 报告 |
| **RNA-seq 转录本组装(剪接图流)** | StringTie / Cufflinks | `transcript_assembly.mbt`：SAM 读段 CIGAR N 操作提取剪接 junction（donor/acceptor + 计数）、每碱基覆盖深度按 M 块差分累计（内含子不计深）、junction 位点切分参考轴为区段（深度按覆盖子范围求均，无覆盖洞不稀释）、剪接有向图（区段为节点、junction 为边，坐标单调即拓扑序）、迭代 DP 最大瓶颈路径贪心流求解 isoform（每轮扣除流量，瓶颈低于阈值停止；剩余深度足额且下游耗尽的区段独立成单外显子 isoform）、coverage/read_count/FPKM 表达量与 GTF 2.2（1-based）输出、JSON 导出；已知简化：不做链感知（strand 由调用方指定）、共享外显子流量竞争由贪心顺序决定 |
| **甲基化位点调用器(Bismark extractor)** | Bismark / MethylDackel | `methylation_caller.mbt`：从 SAM 转化读段逐位点统计甲基化——正链读段（flag 无 0x10，OT 语义）按参考 C 位点读 C/T 记 meth/unmeth（C→T 转化），反链读段（flag 含 0x10，OB 语义）按参考 G 位点读 G/A 记 meth/unmeth（G→A 转化）；上下文按参考判定 CpG/CHG/CHH；CIGAR walk 支持 indel；聚合 (pos, strand) 计数并输出 Bismark TSV（与 `bsseq_parse_bismark` 闭环）与 BSRecord 数组（直接进入 bsseq 平滑/DMR 统计链），补全"比对→调用→分析"的甲基化闭环；已知简化：链语义由 SAM flag 推断（Bismark 由 4-strand 比对决定方向），不做 OT/CTOT 去重 |
| **蛋白稳定性 ΔΔG 与饱和突变扫描** | FoldX / Rosetta ddG-monomer / DMS | `foldx_lite.mbt`：FoldX 风格稳定性分析（筛查级，Cα 统计势能量差法——诚实声明：FoldX/Rosetta 全原子力场与侧链重打包未公开完整，本模块以 DOPE 统计势（复用 `dope_score.mbt`，210 氨基酸对 × 距离 bin）能量差作 ΔΔG 代理，突变保持 Cα 骨架仅替换残基类型）——单点突变 ΔΔG = E(mut) − E(wt)、饱和突变扫描（位点 × 20 aa 矩阵 + 每位点最稳/最不稳突变 + Boltzmann 适合度 exp(−ΔΔG/RT) + 位点 Shannon 熵可突变性）、单点突变文库生成与稳定性排名、TSV/JSON 导出 |
| **泛基因组变异图基因分型** | vg / PGGB | `vg_lite.mbt`：VCF 变异集 + 参考序列构造变异图（变异位点切分参考为块，ref/alt 等位成替代路径节点，重叠变异过滤保图一致性）、source→sink 全路径枚举（每条路径即一条单倍型序列，路径数 = 等位数之积）、图上基因分型（读段对各路径滑窗最小 Hamming 分派，确定性 tie-break，路径计数前二构成二倍体 GT，次高计数为 0 时判纯合）、GFA 1.0 输出（衔接 gfa_io 生态）与 JSON 导出；已知简化：图比对用滑窗 Hamming（vg 为全动态规划图比对） |

### 临床与遗传解读（第九阶段 J1-J6）

| 模块 | 对应工具 | 功能说明 |
| :--- | :--- | :--- |
| **临床变异解读(ACMG 自动化分级)** | ClinVar / InterVar / VEP-plugin | `acmg.mbt`：ACMG 2015（Richards et al.）致病性自动化分级引擎——证据推导（PVS1 LoF 后果、PS1/PP5 ClinVar 同位点致病收录、PM2 低频、PM4 框内 indel、PM6 de novo、PP2/BP1 基因属性、PP3/BP4 计算预测、PS3/BS3 功能实验、BA1/BS1 频率硬约束、BP7 同义远离剪接）、ClinVar 简化 TSV 摄取与查找（星级 ≥2 可信收录、冲突记录不计证据）、ACMG Table 5 组合规则五级分类（致病/可能致病/VUS/可能良性/良性，致病与良性同时满足时冲突降级 VUS）、批量注释与 TSV/JSON 报告；consequence 标签与 `variant_annotation.mbt`/`snpeff.mbt` 的 VEP 语义对齐；已知简化：外部证据（家系共分离/热点区域）由调用方以可选参数输入 |
| **QTL-seq / BSA 混池分离定位** | QTL-seq / MutMap | `qtlseq.mbt`：双混池（突变体池 + 野生型池）VCF 逐双等位 SNP 位点 SNP-index（alt AD/(ref AD+alt AD)，FORMAT AD 解析含 vcf.mbt 整串拆分适配、深度过滤）、ΔSNP-index = mut − wt、滑动窗口聚合（固定网格 1-based 闭区间）、候选区间调用（\|ΔSNP-index\| ≥ 阈值的连续窗口合并、峰值方向标记 mutant/wt 富集）、MutMap 单池模式（wt_index 恒 0 即 mutant SNP-index 自身）、逐窗 TSV 与候选区间 BED（0-based 半开）与 JSON 导出 |
| **circRNA 检测(反向剪接)** | find_circ / CIRI / CircExplorer | `circrna.mbt`：从 SAM split-read 检测环状 RNA——主定位 + 标准 SA 补充标签解析，BSJ（反向剪接）读段判定为 SA 定位整体位于主定位上游（读段跨 junction 后基因组坐标倒退，线性融合/剪接为正向不计）、circRNA 坐标 = [SA 起点, 主定位终点)（0-based 半开，BSJ 断点 = (主终点, SA 起点)）、同断点簇聚合为 BSJ 支持数、最小支持/最小环长过滤、链方向（主与 SA 链一致标链否则 "."）、secondary/supplementary 双计防护、find_circ 风格 TSV（circ_name 命名）与 JSON 导出；已知简化：不做 CIRI 穷举种子扩展（仅 SA split-read）、不区分 Alu 介导环 |
| **蛋白-配体对接(Vina-lite 刚体)** | AutoDock Vina / rDock | `docking.mbt`：刚体对接（诚实定位：构象搜索为口袋内平移格点穷举 × 均匀欧拉角旋转网格 Z-Y-Z 矩阵，无可旋转键扭转；Vina 为遗传算法 + 柔性键）——口袋检测（参考中心邻域收集或 3Å 格点 8Å 邻域原子密度峰值）、打分 = LJ 12-6（元素参数表 σ/ε 组合规则）+ Coulomb（k_e = 332.0637，电荷可选）+ 硬冲突惩罚（r < 0.65σ 时 +100 模拟 repulsion，12Å 长程截断）、配体质心放置与能量升序 top-k 姿势排名、PDBQT 风格姿势输出与 JSON 导出；已知简化：打分为物理势而非 Vina 经验项（gauss/hydrophobic/hbond） |
| **打分可视化 + 结合口袋检测(fpocket 类)** | fpocket / LIGSITE | `docking_pocket.mbt`：补齐 Vina-lite 缺失的打分可视化与 fpocket 类口袋检测——**打分分解**（`docking_score_breakdown` 与 `docking_score` 逐对同语义：LJ 吸引/排斥/静电/冲突四项 + 逐对贡献表 + 12Å 接触对数，守恒不变量 Σpair = total）、**逐残基归属**（`docking_score_per_residue` labels 平行数组 → 残基名/编号/净贡献/接触数，按残基排序）、**打分 SVG 三件套**（四项能量条形图、逐残基贡献发散着色 CA 投影图 蓝吸引→白→红排斥 + 色条图例、top-k 姿势能量谱折线）、**fpocket 类口袋检测**（`docking_detect_pockets`：每原子 kNN 池三元组四面体外接球 α 球（3×3 Cramer 求解 + 半径 1.2-7Å 过滤 + r−tol 空性判定 + 0.1Å 网格去重）→ 距离阈值 union-find 聚类 → 表征（质心中心、α 球并集格点体积、非极性 α 球占比、α 球 4Å 邻域残基归属、启发式排序分 volume×(1+nonpolar)、score 降序 rank））、**口袋叠加 SVG**（受体灰点 + 各口袋 α 球按排名着色描边圆 + 图例）；诚实声明：α 球为 kNN 局部近似（fpocket 用 Qhull 精确 Delaunay），排序分为启发式而非 fpocket SVM druggability，筛查/教学级 |
| **序列设计 / 突变效应预测(ESM zero-shot)** | ESM-1v / ESM-2 (Meier et al. 2021) | `esm_design.mbt`：蛋白质语言模型驱动的突变效应预测与序列设计——**注入式 token 打分器**（`EsmTokenScorer.logits(seq, pos)` 返回 20 AA log-prob，0-based 位置；真实 ESM 推理由宿主提供，模块负责解析/聚合/可视化，离线可测）、**zero-shot 打分**（`esm_zero_shot_score` / `esm_marginal_scores`：Masked-Marginal（掩码前向，论文推荐默认）与 WildType-Marginal 双策略，分数 = log p(mut) − log p(wt)，位点越界/WT 不匹配/非标准残基校验）、**饱和突变扫描**（`esm_saturate`：全位点或子集 × 20 AA 枚举 → `EsmSaturationMatrix`（zero-shot 化行，WT 基线 0），`score_at`/`row`/`summarize` 逐位 best/worst/mean、`top_variants`/`bottom_variants` 排名、`esm_gain_variants`/`esm_deleterious_variants` 热区提取）、**BLOSUM62 代理打分器**（`esm_blosum_proxy_scorer`：BLOSUM half-bit 语义 logits，无 PLM 环境的管道验证，仅 WildTypeMarginal 下语义正确）、**SVG**（饱和矩阵热图 20 AA 行 × 位点列发散色标 红有害→白→蓝有利 + AA/位点标尺、单位点 profile 条形图 WT 标注）；诚实声明：模块不做真实 PLM 推理（打分分辨率与 ESM 无可比性），代理打分器非 PLM，筛查/教学级 |
| **进化约束打分(GERP/phastCons-lite 计算端)** | GERP++ / phastCons / phyloP | `conservation_scores.mbt`：从 MSA 计算逐列约束打分（补全 genomic_scores.mbt"只存不算"的计算端）——GERP-lite 拒绝打分 RS = tree_length × (1 − H_obs/ln4)（熵代理，诚实声明：GERP++ 为中性树似然差；保守列满分、可变列趋零、gap/N 排除与 min_effective 过滤）、phastCons-lite 保守后验（发射对数似然比：conserved 中心模型 p_keep=0.95 vs 均匀中性，logistic 压缩 0-1）、两状态 Viterbi 解码保守区段（固定转移概率 + 逐位后验均值）、GenomicScores 容器写入闭环（`conservation_to_gscores` + score_at/range_score 检索）、TSV/JSON 导出 |
| **Web/API 服务化(传输无关 HTTP)** | FastAPI / Flask 服务化惯例（原生 Biotite 缺失） | `web_api.mbt`：结构解析/比对/可视化封装成 HTTP 服务——**传输无关核心**（`web_parse_request` 原始请求文本解析（request line + headers trim + query URL 解码 UTF-8 感知 + body）、`web_render_response` 响应构造、`handle_raw` 字节进字节出为宿主接入点，真实 socket/WASM host 由宿主桥接，与注入式 fetch 客户端惯例互为镜像）、**BioApiServer 内存服务**（结构库 ID 引用 s1/s2... + 轨迹库 t1...、`register_route` 自定义端点、`/a/{id}/b` 通配路由 + 404/405 语义）、**解析域端点**（POST /api/structures 上传 PDB → 摘要 JSON（atoms/residues/chains/mean_bfactor）、GET 列表/单个、GET .../sequence FASTA、DELETE）、**比对域端点**（POST /api/align/tm?ref&mob TM-align JSON、GET /api/align/matrix?ids 批量 TM 矩阵、GET /api/search?query&k top-k 近邻、GET /api/clusters?cutoff 折叠聚类）、**可视化域端点**（GET /api/viz/{id}/ca.svg CA 投影、/api/viz/align.svg 对齐距离 profile、/api/clusters.svg 聚类热图、/api/search.svg 检索条形图，image/svg+xml）、**轨迹域端点**（POST /api/trajectories 多帧 PDB（`>>>>` 分隔）→ GET .../{id}/rmsf.svg / pca.json（含 cosine content）/ fel.svg，复用 flexibility_analysis）；错误统一 JSON {"error":...}；诚实声明：HTTP/1.1 教学级子集（无 chunked/gzip/TLS/并发/鉴权/持久化，内存态重启即失）、CA 提取与 TM-align O(n²) 教学级成本、多帧为自定义分隔格式、筛查/教学/原型级 |
| **格式互操作: mmCIF 字典校验 + PDB 验证 + 查看器导出** | wwPDB validation / mmCIF dictionary / PyMOL / ChimeraX | `structure_interop.mbt`：格式与互操作三件套——**mmCIF 字典校验**（`sti_cif_validate_dictionary`/`sti_cif_validate_block`：教学级 mmCIF 词典白名单子集——loop 列数一致性、_atom_site 必填 item（group_PDB/id/type_symbol/label_atom_id/label_comp_id/Cartn_xyz/occupancy/B_iso 等 15 项）、数值/值域规则（occupancy ∈ [0,1]、B_iso ≥ 0、group_PDB ∈ {ATOM,HETATM}、非数值 error）、未知 category 警告 + issue 列表（error/warning 分级）与 wwPDB 风格文本报告）、**PDB 验证报告**（`sti_pdb_validate`：格式/完整性层 8 项检查——坐标有限性（NaN/超界）、occupancy 范围、B 因子范围（负 error/>500 警告）、元素字段、标准残基主链原子完整性（CA-only 轨迹自动跳过，含 N/C/O 才检查）、残基编号顺序、未知残基白名单、原子间距冲突复用 structure_validate.detect_clashes → `sti_pdb_report_text`）、**查看器脚本导出**（`sti_export_pymol`(.pml)/`sti_export_chimerax`(.cxc)：load/open + 样式枚举（Cartoon/Sticks/Surface/BallStick）+ 着色枚举（Spectrum/ByChain/ByElement/Single）+ 残基高亮（`sti_merge_resi_ranges` 连续区段自动合并 "5-7,12"）+ 对象名清洗 + 统计注释头）；诚实声明：mmCIF 词典为教学级白名单子集（非官方 mmcif.4.x 万余 item）、PDB 验证不含 RSRZ/进阶几何指标、冲突检测 O(n²) 建议 ≤2000 原子、导出命令为教学级近似映射、筛查/教学/原型级 |
| **缓存与批量管线: 本地索引 + 断点续跑 + 并发下载** | BiocFileCache / snakemake 类管线惯例（原生 Biotite 缺失） | `structure_pipeline.mbt`：批量结构获取管线三件套——**注入式文件系统**（`StpFileSystem`：list_dir/read_file/write_file/file_size/file_mtime 回调集，宿主桥接真实 fs，`stp_mem_fs` 内存实现离线可测，与 fetch~ 注入惯例互为镜像）、**本地结构库索引**（`StpLocalStructureIndex.scan` 目录扫描：扩展名过滤 .pdb/.cif、文件名去扩展名得结构 ID、元数据（大小/mtime/ATOM 行计数，PDB 与 mmCIF 数据行通用）、**增量刷新**（mtime+size 变化重读、消失文件移除）→ `get`/`list`/`stats` 检索与 `load_file` 衔接 parse_pdb/parse_mmcif）、**断点续跑**（`StpBatchJournal`：任务状态机 pending/running/done/failed + attempts + error（TSV 明文持久化 `save_text`/`load_text` + fs 落盘恢复，error 内 tab/换行清洗，空 error 不覆盖历史失败原因），`pending` 恢复后跳过已完成项）、**并发下载**（`stp_batch_download`：wave 调度器每 wave `concurrency` 个任务交错推进 + journal 联动（跳过 done、`retry_failed` 失败重试、`journal_path` 每 wave 落盘断点）+ 逐任务 outcome 报告 done/failed/skipped）；诚实声明：MoonBit 无原生线程/async——并发为 wave 划分调度抽象（真并行取决于宿主注入 fetch 是否异步，调度语义确定性可测）、fs 注入无原子写/锁/路径安全（崩溃恢复依赖每 wave journal 落盘）、元数据仅数 ATOM/HETATM 行不解析 header、.gz 不在默认扫描范围、journal 为无版本 TSV、筛查/教学/原型级 |

## 架构设计

### 项目结构

```
IvanAXu/BioSeqs/
├── moon.mod                          # 模块配置 (name="IvanAXu/BioSeqs", version=0.1.16)
├── src/                              # 源代码（1439 个 .mbt 模块）
│   ├── seq.mbt                       # Bio.Seq 序列对象
│   ├── seqio.mbt / fasta_io.mbt / ... # 序列 I/O（30+ 种格式）
│   ├── alignment.mbt / align_*.mbt   # 比对算法 + 20+ 种比对格式严格 API
│   ├── searchio.mbt / blast_*.mbt / ... # 搜索结果解析（BLAST/HMMER/Infernal/...）
│   ├── phylo.mbt / tree_*.mbt / parsimony.mbt / parsimony_tree.mbt / paml_*.mbt # 发育树 + 最大简约建树 + PAML 分子进化
│   ├── pdb*.mbt / mmcif*.mbt / binary_cif.mbt / ... # 结构分析与格式
│   ├── sam.mbt / bam.mbt / bgzf.mbt / vcf.mbt / cram.mbt / cram_v3_write.mbt / cram_wbtest.mbt # NGS 文件（BGZF 压缩/随机访问、标准 CRAM 3.0 写出）
│   ├── lazy_parsers.mbt / index_builders.mbt / bgzf_dynamic.mbt # NGS 惰性解析 / BAI·TBI·CSI 增量索引 builder / dynamic Huffman 压缩
│   ├── pysam_cli.mbt / pysam_extra_ops.mbt / pysam_csq.mbt / bcftools_view_ops.mbt / bcftools_query_format.mbt / bcftools_stats.mbt / samtools_coverage.mbt / samtools_subsample.mbt / bcftools_annotate.mbt / bcftools_norm_ref.mbt / bcftools_reheader.mbt / bam_bed_filter.mbt / samtools_mpileup.mbt / bam_sort_split.mbt / bcftools_convert.mbt # Pysam 风格 CLI（samtools/bcftools 分派、consensus/gtcheck/ampliconstats/csq、view 选择、stats 完整段、coverage/bedcov、subsample）
│   ├── seqio_index.mbt / ncbiblast_web.mbt # SeqIO 字节偏移索引 / NCBI WWW qblast 客户端
│   ├── genomic_ranges.mbt / iranges.mbt / plyranges.mbt # 区间操作
│   ├── deseq2.mbt / edger.mbt / limma.mbt / rankprod.mbt / geneset_tests.mbt / seurat.mbt / ... # Bioconductor 分析套件
│   ├── gds.mbt / snprelate.mbt / genomic_scores.mbt / splatter.mbt # SeqArray GDS 容器 / SNPRelate 亲缘分析 / GenomicScores / splatter 模拟
│   ├── de_bruijn.mbt / suffix_array_tree.mbt / olc.mbt / bwt_fm.mbt # 序列组装四大算法
│   ├── crispr.mbt / gwas_plot.mbt / fusion.mbt / motif_discovery.mbt / wnn.mbt / fba_lite.mbt / genome3d.mbt # 第四阶段: CRISPR 设计/GWAS 可视化/融合基因/motif 发现/WNN 整合/FBA 代谢/3D 基因组
│   ├── poa.mbt / mmseqs.mbt / cooler.mbt / parquet.mbt / bppar.mbt / mhc.mbt / vdj.mbt / airr.mbt / kallisto_lite.mbt / gatk_lite.mbt / multiqc_lite.mbt / minimap.mbt / medaka_lite.mbt / structure_screening.mbt # 第二、三阶段: POA 图比对/蛋白搜索/cooler/parquet/并行调度/MHC/VDJ 组库/AIRR/kallisto/GATK/MultiQC/长读长/结构筛查
│   ├── umi.mbt / codon_optimizer.mbt / read_simulator.mbt / variant_benchmark.mbt / phylo_clock.mbt / kraken_lite.mbt # 第五、六阶段: UMI/密码子优化/读段模拟/变异检出基准/分子钟/宏基因组丰度
│   ├── phase_lite.mbt / assembly_graph.mbt / gvcf.mbt / pedigree_qc.mbt / gwas_regression.mbt # 第七阶段: VCF 定相 / 组装图简化与抛光 / gVCF 联合分型 / 家系一致性 QC / GWAS 回归闭环
│   ├── mutect_lite.mbt / bam_postprocess.mbt / transcript_assembly.mbt / methylation_caller.mbt / foldx_lite.mbt / vg_lite.mbt # 第八阶段: 体细胞变异检出(Mutect2 LOD) / BAM 后处理(fixmate/markdup/BQSR) / 转录本组装(剪接图流) / 甲基化调用器(Bismark extractor) / 蛋白稳定性 ΔΔG(FoldX-lite) / 泛基因组变异图分型(vg-lite)
│   ├── acmg.mbt / qtlseq.mbt / circrna.mbt / docking.mbt / docking_pocket.mbt / esm_design.mbt / conservation_scores.mbt / structure_search.mbt / flexibility_analysis.mbt / web_api.mbt / structure_interop.mbt / structure_pipeline.mbt # 第九阶段: ACMG 2015 临床致病性自动化分级 + ClinVar 摄取 / QTL-seq 混池分离定位(SNP-index) / circRNA 检测(反向剪接 BSJ) / 蛋白-配体刚体对接(Vina-lite) / 打分分解可视化+fpocket 类口袋检测 / ESM zero-shot 突变效应打分+饱和突变扫描 / 进化约束打分(GERP/phastCons-lite) / 结构聚类与检索(TM-align 批量叠合+折叠聚类+近邻搜索) / 轨迹柔性分析(对齐 RMSF+PCA+FEL 自由能景观) / Web/API 服务化(传输无关 HTTP+REST 端点) / 格式互操作(mmCIF 字典校验+PDB 验证+PyMOL/ChimeraX 导出) / 缓存与批量管线(本地结构库索引+断点续跑+并发下载)
│   ├── hla_typing.mbt / sv_caller.mbt # 第十阶段 K 系列: HLA 分型(NGS 读取水平) / 长读长 SV 检测(CIGAR + SA tag)
│   ├── statistics.mbt / kmeans.mbt / hmm.mbt / neural_network.mbt / ... # ML 与统计
│   └── utils.mbt / data.mbt / ...    # 通用工具与常量
├── examples/                         # 示例程序（585 个演示 demo）
│   ├── basic_seq/                    # 基础序列操作
│   ├── seqcode_demo/ / seq_utils_demo/ # SeqUtils 序列工具（gc_fraction/GC123/nt_search/六框翻译/seq3/seq1）
│   ├── codon_utils_demo/               # CodonUtils 密码子分析（NCBI 27 表/GC123/六框翻译/CAI/Nc Wright 1990/表元数据）
│   ├── pqs_demo/                     # pqsfinder G-四链体检测（评分系统/双链/deep density 与 maxScores/overlapping/序列提取）
│   ├── melting_temp_demo/            # MeltingTemp 解链温度（Tm_GC 八套公式/Tm_NN 近邻热力学/盐与 Mg2+/错配/DMSO）
│   ├── protparam_demo/               # ProtParam 蛋白参数（MW/pI/不稳定指数、flexibility 柔性、protein_scale 滑窗、28 种 GRAVY scale、消光系数、结构分数）
│   ├── dnacopy_demo/                 # DNAcopy CBS 拷贝数分割（sdundo 合并/多染色体）
│   ├── copynumber_demo/              # copynumber PCF 分段常数拟合（madWins 离群值/pcf_plain/multiPCF 共享分段）
│   ├── cage_demo/                    # CAGEr CAGE 数据 TSS 分析（CTSS 聚类/TSS 形状分类/差异 TSS 使用）
│   ├── tfbstools_demo/               # TFBSTools 转录因子结合位点（JASPAR 矩阵/PFM→PWM/序列扫描/富集分析）
│   ├── conumee_demo/                 # conumee 拷贝数统一接口（CBS 分段/基因注释/样本比较/ASCII 图）
│   ├── regione_r_demo/               # regioneR 区域置换检验（随机化/mask/permTest）
│   ├── minet_demo/                   # minet 互信息网络（离散化/MIM/ARACNE/CLR/MRNET/AUROC 验证）
│   ├── qvalue_demo/                  # qvalue FDR 全流程（π₀ smoother/bootstrap、q-value/pFDR、lfdr、empPvals、BH 对比）
│   ├── multtest_demo/                # multtest 多重检验（九种 rawp 校正/ABH·TSBH h₀、mt.reject、置换 maxT/minP）
│   ├── swfdr_demo/                   # swfdr 协变量 FDR（lm_pi0 unit.spline/smooth.spline、lm_qvalue）与 rounded/truncated science-wise EM
│   ├── rankprod_demo/                # RankProd 秩积/秩和差异表达（全配对 RP/RS、精确 p 值、pfp、topGene 显著表）
│   ├── restriction_demo/             # Bio.Restriction 克隆图谱（1088 酶库/批量酶切表、线性+环状片段、双酶切、相容粘性端、同裂酶、Analysis 过滤）
│   ├── alignment_frequencies_demo/   # Bio.Align MSA 统计（替换计数矩阵/列频率/保守位点/序列权重/log-odds）
│   ├── bio_cluster_demo/             # Bio.Cluster 数值聚类（8 种距离/层次聚类/k-means/k-medoids/SOM/PCA/Record）
│   ├── hmm_markov_model_demo/        # 经典 Bio.HMM（构建器/Viterbi/前向-后向/Baum-Welch/KnownState 训练）
│   ├── togows_demo/                  # Bio.TogoWS（percent quoting/URL 构造/entry/search/convert/限速）
│   ├── apcluster_demo/               # apcluster 亲和传播（消息传递/exemplar/4 种相似度/apclusterK 定 K/噪声 runs）
│   ├── kegg_rest_demo/               # Bio.KEGG.REST（info/list/find/get/conv/link URL 构造/多条目/限速）
│   ├── scop_raf_dom_demo/            # Bio.SCOP.Raf/Dom（RAF 解析/索引/域切割/ATOM 提取/DOM 往返）
│   ├── entrez_eutils_demo/           # Bio.Entrez E-utilities（EInfo/ESearch+history/EFetch/EPost/ESummary/ESpell/ELink/EGQuery/ECitMatch/请求日志）
│   ├── bgzf_demo/                    # Bio.bgzf（BgzfWriter 压缩/bgzf_blocks 块扫描/BgzfReader 虚拟偏移 seek/read/readline）
│   ├── bigwig_demo/                  # rtracklayer BigWig（BigWig 二进制写读、intervals/values 查询、mean/min/max/cov/sum/std 分箱统计、错误拒绝）
│   ├── motif_thresholds_demo/        # Bio.motifs.thresholds（PSSM 打分分布 DP、FPR/FNR/balanced/patser 阈值、偏背景与 pseudocount）
│   ├── geneset_tests_demo/           # limma 竞争性基因集检验（rankSumTestWithCorrelation、cameraPR、camera.default 固定/估计基因间相关）
│   ├── qblast_demo/                  # Bio.Blast.NCBIWWW（mock fetch 演示 PUT 提交/SearchInfo 轮询/结果下载全流程）
│   ├── blat_psl_demo/                # Bio.SearchIO.BlatIO（blat-psl/PSLX 解析、负链重定向、蛋白 3:1 block、millibad/score、写回往返、SearchIO 转换）
│   ├── ropls_demo/                   # ropls（NIPALS PCA、PLS/PLS-DA、OPLS-DA、VIP、R2/Q2 交叉验证、响应置换检验）
│   ├── seqio_index_demo/             # Bio.SeqIO.index（FASTA 字节偏移索引/get_raw 原始切片/get 按 ID 随机解析）
│   ├── gds_demo/                     # SeqArray（seqVCF2GDS 导入/GDS 节点树/sample+variant 过滤/剂量与 seqSummary）
│   ├── snprelate_demo/               # SNPRelate（SnpStats/KING 亲缘/IBD k0-k1/IBS 距离/EIGMIX PCA/LD 剪枝）
│   ├── genomic_scores_demo/          # GenomicScores（population 安装/step+linear 插值/区间汇总/批量抓取）
│   ├── splatter_demo/                # splatter（基础模拟/分组 DE/批次效应/dropout/pseudotime 路径/RNG 流）
│   ├── phylo_applications_demo/      # Bio.Phylo.Applications（FastTree/PhyML/RAxML 命令行构建）
│   ├── tree_construction_demo/       # DistanceCalculator（identity/blastn/BLOSUM62 全模型距离 + UPGMA/NJ/WPGMA 建树）
│   ├── parsimony_tree_demo/          # Bio.Phylo.TreeConstruction 最大简约（Fitch/Sankoff 打分、NNI 爬山、默认 identity-UPGMA 起始树、中点定根）
│   ├── phylo_bootstrap_demo/         # Bio.Phylo.Consensus（strict/majority/Adam 共识树 + get_support 支持度 + 比对列 bootstrap）
│   ├── propeller_demo/               # speckle propeller（细胞类型比例变换、moderated t/ANOVA、robust eBayes、normCounts、Beta 参数）
│   ├── substitution_matrices_demo/   # 替换矩阵注册表与 30 个 Biopython 权威矩阵（IUPAC NUC.4.4/BLOSUM/PAM/密码子）
│   ├── datastore_demo/               # Bio.Datastore（MD5/BagIt 清单/标签/fetch-through 缓存/校验）
│   ├── pdb_demo/ / phylo_demo/       # 结构与发育树
│   ├── deseq2_demo/ / edger_demo/ / limma_demo/ / rankprod_demo/ # 差异表达
│   ├── ebseq_demo/ / matrixeqtl_demo/ / dmrcate_demo/ / gostats_demo/ / lefse_demo/ / dose_demo/ / pathway_demo/ / gosemsim_demo/ / dada2_demo/ / decipher_demo/ / treeio_demo/ / tidytree_demo/ / motif_matrix_demo/ / ic_rebuild_demo/ / abstract_property_map_demo/ / primersearch_demo/ / motif_clusterbuster_demo/ / nexus_trees_demo/ / isoelectric_point_demo/ / quaternion_superimposer_demo/ / msigdbr_demo/ / ashr_demo/ / ebimage_demo/ / mirna_targets_demo/ / orfik_demo/ / xcms_peaks_demo/ / rrvgo_demo/ / pgsea_demo/ / pathview_demo/ # EBSeq/eQTL/DMR/GO/LEfSe/DOSE / Pathway / GOSemSim GO语义相似度 / DADA2 ASV推断 / DECIPHER序列分析 / treeio树I/O / tidytree tidy操作 / motif矩阵 / NeRF内坐标重建 / 残基属性映射 / 引物搜索 / 聚类motif / Nexus树集合 / 等电点 / Quaternion叠合 / MSigDB基因集库 / 自适应收缩 / 细胞影像分析 / miRNA靶标预测 / ORFik风格ORF检测 / xcms色谱峰检测 / rrvgo GO术语冗余去重 / pgsea参数化基因集富集 / pathview KEGG通路可视化 / polypose_demo/ / xms_demo/ / colorspiral_demo/ # polypose多构象PDB结构 / xms加权位点+microRNA motif格式 / colorspiral HSV颜色螺旋配色
│   ├── seurat_demo/ / milo_demo/ / monocle3_demo/ # 单细胞
│   ├── scanpy_e2e_demo/            # scanpy 单细胞流水线（read_10x_mtx→normalize→log1p→pca→neighbors→louvain/leiden→diffmap/dpt→umap→paga）
│   ├── skallel_e2e_demo/          # scikit-allel 群体遗传（VCF→基因型/单倍型→iHS/nSL/LD/PCA + SFS/HW/Patterson Fst）
│   ├── de_bruijn_demo/ / olc_demo/   # 序列组装算法
│   ├── crispr_demo/ / gwas_plot_demo/ / fusion_demo/ / motif_discovery_demo/ / wnn_demo/ / fba_demo/ / genome3d_demo/ # 第四阶段 F1-F7（CRISPR 设计/GWAS 图/融合基因/motif 发现/WNN/FBA/3D 基因组）
│   ├── poa_demo/ / mmseqs_demo/ / cooler_demo/ / parquet_demo/ / bppar_demo/ / mhc_demo/ / vdj_demo/ / kallisto_lite_demo/ / gatk_lite_demo/ / multiqc_lite_demo/ / longread_demo/ / structure_screening_demo/ # 第二、三阶段（POA/蛋白搜索/cooler/parquet/并行/MHC/VDJ/kallisto/GATK/MultiQC/长读长/结构筛查）
│   ├── umi_demo/ / codon_optimizer_demo/ / read_simulator_demo/ / variant_benchmark_demo/ / treetime_demo/ / kraken_lite_demo/ # 第五、六阶段（UMI/密码子优化/读段模拟/变异检出基准/分子钟/TreeTime/宏基因组丰度）
│   ├── phase_demo/ / assembly_graph_demo/ / gvcf_demo/ / pedigree_qc_demo/ / gwas_regression_demo/ # 第七阶段（读段定相；组装图简化与抛光；gVCF 联合分型；家系一致性 QC；GWAS 回归闭环）
│   ├── mutect_lite_demo/ / bam_postprocess_demo/ / transcript_assembly_demo/ / methylation_caller_demo/ / foldx_lite_demo/ / vg_lite_demo/ # 第八阶段（体细胞变异检出：LOD/过滤/TMB/VCF/突变签名闭环；BAM 后处理：fixmate/markdup/BQSR 链；转录本组装：junction/贪心流/GTF/FPKM 闭环；甲基化调用：转化读段→逐位点计数→bsseq 统计链闭环；蛋白稳定性：单点 ΔΔG→饱和扫描→文库排名闭环；变异图分型：VCF→图→路径→GT 闭环）
│   ├── acmg_demo/ / qtlseq_demo/ / circrna_demo/ / docking_demo/ / docking_pocket_demo/ / esm_design_demo/ / conservation_demo/ / structure_search_demo/ / flexibility_analysis_demo/ / web_api_demo/ / structure_interop_demo/ / structure_pipeline_demo/ # 第九阶段（临床变异解读：ClinVar 摄取→证据推导→五级分类→报告闭环；QTL-seq 定位：双池 SNP-index→ΔSNP-index 滑窗→候选区间 BED 闭环；circRNA 检测：BSJ split-read→聚合过滤→circRNA 记录闭环；蛋白对接：口袋检测→构象枚举→能量排名→姿势输出闭环；口袋+打分：打分分解→逐残基归属→α 球口袋→SVG 可视化闭环；序列设计：zero-shot 打分→饱和扫描→top/热区→SVG 闭环；约束打分：MSA→GERP-lite→后验→保守区段→打分容器闭环；结构检索：TM 批量矩阵→折叠聚类→近邻 top-k→SVG 闭环；柔性分析：对齐 RMSF→柔性段→B-factor 验证→PCA→FEL 双盆地→SVG 闭环；Web/API：上传→解析→比对→检索→SVG→轨迹→自定义端点闭环；互操作：mmCIF 校验→PDB 验证报告→.pml/.cxc 导出闭环；批量管线：下载→断点续跑→本地索引→增量刷新→加载闭环）
│   ├── hla_typing_demo/ / sv_caller_demo/ # 第十阶段 K 系列（HLA 分型：参考序列库→读取比对→GL String 闭环；SV 检测：CIGAR/SA tag→DEL/INS/DUP/INV/BND→深度置信度闭环）
│   └── ... （更多 examples/*_demo/）
├── test/
│   ├── moonbit/                      # MoonBit 单元测试（1043 个测试文件，19246 用例）
│   │   ├── bio_seq_test.mbt / seqio_wb_test.mbt / ...
│   │   ├── alignment_test.mbt / pdb_test.mbt / phylo_test.mbt / ...
│   │   ├── deseq2_test.mbt / rankprod_test.mbt / seurat_test.mbt / scran_test.mbt / ...
│   │   └── ...
│   └── python/                       # Python 参考实现与对比脚本
│       ├── python_reference.py / python_seqio_reference.py / ...
│       ├── compare.sh / compare_seqio.sh
│       └── python_bench.py
└── cmd/                              # 命令行工具
    ├── main/                         # Seq 基础测试工具
    ├── seqio_main/                   # SeqIO 测试工具
    ├── alignio_main/                 # AlignIO 测试工具
    ├── bench/                        # 性能基准测试
    └── bio/                          # bio 多子命令 CLI(gc/stats/fq-qc/rc/trans/info)
```

### bio 命令行工具

`cmd/bio` 提供 seqkit 风格的多子命令 CLI（`moon run cmd/bio -- <子命令> [序列文本|--demo]`）：

| 子命令 | 功能 |
|---|---|
| `gc` | FASTA GC 含量（逐条 + 合计） |
| `stats` | FASTA 统计：条数/总长/均值/最短/最长/N50 |
| `fq-qc` | FASTQ 基础质控：reads 数/读长分布/平均质量/GC（流式逐条处理） |
| `rc` | 反向互补（FASTA 输入输出） |
| `trans` | 翻译为蛋白（框 1，NCBI 表 1，无效密码子报告不中断） |
| `info` | 每条记录摘要：id/长度/GC%/分子量 |

示例：`moon run cmd/bio -- stats "$(cat seqs.fasta)"`、`moon run cmd/bio -- fq-qc --demo`。
注：MoonBit core 暂无文件系统接口，序列文本经参数传入；宿主程序读取文件后调用库 API 可获得完整文件处理能力。

### 样例测试

```bash
moon build                                              # ✅ 成功
moon test                                               # ✅ 19246 个测试全部通过（test/moonbit 包）
```

---

## 构建与测试

### 工具链版本

已验证的 MoonBit 官方工具链版本：

| 组件 | 版本 |
| :--- | :--- |
| `moon` | `0.1.20261104` (940aa18 2026-11-04) |
| `moonc` | `v0.10.20+65efd5b93` (2026-11-05) |
| `moonrun` | `0.1.20261104` (940aa18 2026-11-04) |

安装与更新：`curl -fsSL https://cli.moonbitlang.com/install/unix.sh | bash`

### 目标后端

`moon.mod` 声明 `preferred_target = "wasm-gc"`。项目无第三方依赖，纯 MoonBit core 实现，已验证可在以下全部后端构建与运行测试：

| 后端 | 构建 | 测试 |
| :--- | :--- | :--- |
| `wasm-gc`（默认） | ✅ | ✅ 17390 通过 |
| `wasm` | ✅ | ✅ 17390 通过 |
| `native` | ✅ | ✅ 17390 通过 |
| `js` | ✅ | ✅ 17390 通过 |

> `wasm` 后端测试需配合两项措施：① `ulimit -s unlimited` 规避 `moonc link-core` 阶段的栈溢出；② `--release` 优化模式缩减 `moonbit__init` 函数的 local 数量（默认 debug 模式下该函数因合并 1206 个源模块 + 840 个测试模块的初始化代码而超出 WebAssembly single-function local 上限）。`js` 后端无此限制，默认模式即可运行测试，但需 Node.js 运行时。CI 中仅对 `wasm` 应用 `--release`。

```bash
moon build                              # 构建项目（默认 wasm-gc）
moon build --target native              # 指定后端构建
moon test                               # 运行全部测试 (19246 个测试用例，test/moonbit 包)
moon test --target native               # 指定后端运行测试
```

### wasm 后端构建与测试

`wasm` 后端（非 wasm-gc）在构建大型测试二进制时会触发两项工具链限制，需额外参数才能完成测试。**构建**不受影响，仅**测试**需要特殊处理。

#### 构建（无需特殊参数）

```bash
moon build --target wasm                # 构建全部包为 wasm
moon build --target wasm --package IvanAXu/BioSeqs/src   # 仅构建库
```

#### 测试（需 `ulimit` + `--release`）

```bash
ulimit -s unlimited                     # 规避 moonc link-core 阶段栈溢出
moon test --target wasm --release       # --release 缩减 moonbit__init 函数的 local 数量
```

**两项参数缺一不可**：

| 参数 | 作用 | 缺失后果 |
| :--- | :--- | :--- |
| `ulimit -s unlimited` | 提升进程栈上限，使 `moonc link-core` 能完成 1206 源模块 + 840 测试模块的链接 | `Error: Stack overflow`（moonc ICE） |
| `--release` | 开启优化，消除 `moonbit__init` 函数中的冗余局部变量，降至 WebAssembly 单函数 50000 locals 上限以内 | `CompileError: local count too large` |

> 原因：debug 模式（`-O0`）下 `moonbit__init` 会合并全部模块的初始化代码，局部变量数超出 WebAssembly 限制；`--release` 优化后即可通过。`wasm-gc` 与 `native` 后端无此限制，可直接 `moon test`。

#### 在 CI 中使用

GitHub Actions 的 `ubuntu-latest` runner 默认栈空间充足，仍建议在测试步骤前设置 `ulimit -s unlimited`。本项目 CI 已统一配置：

```yaml
- name: Moon test (wasm)
  run: |
    ulimit -s unlimited
    moon test --target wasm --release
```

> 注：MoonBit core 暂无文件系统接口，CLI 工具的序列文本经命令行参数传入；宿主程序读取文件后调用库 API 可获得完整文件处理能力。

---

## Biotite API 覆盖对照（2026-12-01 盘点，基于仓库 4a6c620e）

| Biotite 模块 | 本仓库状态 | 主要缺口/降级 |
|---|---|---|
| structure.AtomArray/BondList | 完整 | Substructure 视图已提供（坐标写透父 AtomArray，可 filter/to_atom_array）；BondList 已用惰性 CSR 邻接（get_neighbors/are_bonded 为 O(degree)） |
| structure.superimpose/sasa/filter/CellList | 完整 | 同序原子对叠合；SASA 需显式点数/探针 |
| structure.rings / hbond / info.radii | 完整（R13 官方语义） | rings：find_aromatic_rings（芳香键子图 AROMATIC/AROMATIC_SINGLE/DOUBLE/TRIPLE 四型的最小环基——networkx minimum_cycle_basis 贪心 + GF(2) 边位集线性无关贪心）+ find_stacking_interactions（三条件：质心距²<6.5²、平面角 0/π₂ 容差 30°、lateral shift 档位组合）+ find_pi_cation_interactions（charge>0、距<5.0、法向-质心向量角 30°）+ PiStacking PARALLEL/PERPENDICULAR；hbond：Baker-Hubbard（D-H..A 角>120° 且 H..A 距≤2.5Å、BondList 双向 H 关联最高 donor 索引胜出、selection 三段分解+7 组合、AtomArray/Stack 双版 triplets+mask+hbond_frequency；periodic 不移植、无 BondList 距离回退不移植）；info.radii：vdw_radius_protor（ProtOr (元素,价态,H 数) 组表逐字含 BR 1.85 官方值、CCD 子集 20 标准氨基酸+HOH 键表〔RCSB chem_comp_bond，官方 setup_ccd.py 同源数据〕、元素 CCD+官方 _guess_element 回退、氢原子/未知原子/无 ProtOr 组→None）+ bond_type（(value_order,aromatic_flag) 七型映射双向查询）；BondType 补 AROMATIC_SINGLE/DOUBLE/TRIPLE 三变体 |
| structure.annotate_sse / DSSP | 部分 | 已提供 Biotite 风格 `annotate_sse`（逐残基 a/b/c）；`AtomArray::annotate_sse` 保留 PseaResult(H/E/C)；DSSP 需 Chain |
| structure.io pdb/mmcif/bcif/dcd/mol | 完整（内存） | PDB 已支持 CONECT 读写（按键对出现次数区分单/双/三键）；mmCIF 写回 _entry/_entity/_pdbx_poly_seq_scheme/_atom_site（含 auth_seq_id/asym/atom、ins_code）及 _cell/_symmetry；无文件句柄 |
| structure.io mmtf / npz | 部分 | NPZ 读 STORED/DEFLATE/ZIP64（≤2GB）、写 DEFLATE（≤65505 字节真 LZ77+Huffman 压缩，更大或不可压缩回退 STORED），coords/注解/box 往返，Fortran 顺序重排、i8/u8 完整 64 位、hetero/ins_code/atom_id 往返；MMTF 支持 MessagePack 二进制读写（codec 1–5、RLE+delta、坐标 ×1000；写出对相同残基类型做 groupList 去重、bFactor/occupancy 列表写出并读回） |
| structure.graphics.plot_structure | 部分 | 仅 SVG 2D 投影，无 3D 渲染 |
| structure.interface PyMOL/ChimeraX | 缺失 | 无会话/脚本桥 |
| sequence.Seq/Alphabet/Annotation | 部分 | 已补 ProteinSequence/NucleotideSequence 专用类；无完整 LetterAlphabet/Polymer 泛型层级 |
| sequence.align | 部分 | 已补 Alignment.trace（Biotite 形状 (k,n,3)）；矩阵比对 `align_optimal_matrix`（全局+线性 gap）与 `align_optimal_affine`（全局/局部 + 仿射 gap）；`align_optimal_all` 枚举全部并列最优全局比对（对位 Biotite `max_number_of_alignments`，无序顺序、`max_alignments` 截断） |
| sequence.search / typing | 部分 | 已补 naive/regex、Phred 与 AminoAcid/Nucleotide 枚举（一二三字母编解码）；无完整 LetterAlphabet/Polymer 泛型 |
| sequence.io fasta/fastq/genbank/embl/newick | 完整（内存） | EMBL/Newick 为 File 薄类，无流式 |
| database entrez/rcsb/uniprot/pubchem | 部分 | 仅 URL/解析层，无真实 HTTP；Rfam 缺失 |
| sequence.db RefSeq/Ensembl/GenBank | 部分 | 离线内存索引 + accession 规范化 + 官方 fetch URL 构造；无真实 HTTP |
| application mafft/muscle/blast/phyml | 部分 | 内部替代算法或参数构造，不执行外部进程 |
| application pymol/chimerax/tcoffee | 缺失 | 平台/进程限制 |

## Bioframe 区间 API

BioSeqs 的 `bf_*` 区间层主要入口：

- 核心算子：`bf_interval_index`、`bf_overlap_join`、`bf_merge`、`bf_complement`、`bf_subtract`、`bf_union`
- 序列/覆盖：`bf_base_composition`、`bf_frac_gc`、`bf_coverage_weighted`（`weight_mode="sum"|"max"|"min"|"mean"`）、`bf_coverage_bedgraph`、`bf_bam_to_bedgraph`、`bf_bam_to_bigwig`
- IO/格式：`bf_read_table`（`schema_hint` 消歧）、`bf_bed12_expand`、`bf_bed12_fold`、`bf_plot_intervals`、`bf_plot_genes`
- 互操作：`bf_intervals_to_granges`、`bf_granges_to_intervals`、`bf_intervals_to_tidified`、`bf_bedgraph_to_intervals`
- 校验：`bf_validate`、`bf_check_intervals`、`bf_validate_or_raise`
- Gap 资源：`bf_fetch_gaps_from_ucsc`（`gap_text` 本地表、`use_builtin_gaps` 内置精选）、`bf_assembly_gaps`、`bf_parse_gaps_tsv`
- IO 扩展：`bf_read_bigwig`、`bf_read_bigbed`、`bf_read_chromsizes`、`bf_load_fasta`、`bf_read_alignments`/`bf_read_alignments_intervals`（SAM/BAM）、`bf_read_tabix`/`bf_read_tabix_region`/`bf_read_tabix_table`（列解析：BED3+ chrom/start/end 数值列 + 命名列 extras，列名取 `#` header 或 BED 规范名）、`bf_read_pairix`（`.px2` 完整结构解析（per-pair bin/chunk/linear 记录逐项走查校验），有序 `chrom1|chrom2` pair 键门禁，键不命中回退单名门禁，chunk 不 seek、记录线性扫描，空/非法索引回退纯线性）
- 区间扩展：`bf_mark_runs`、`bf_merge_runs`、`bf_digest`（58 酶名表含同裂酶别名）、`bf_frac_gene_coverage`、`bf_frac_mapped`
- 兼容别名：`bf_to_bed`、`bf_to_ucsc_colorstring`、`bf_select_mask`/`bf_select_indices`/`bf_select_labels`、`bf_is_bedframe`/`bf_is_covering`/`bf_is_tiling`/`bf_is_chrom_dtype`、`bf_from_dict`/`bf_from_any`、`bf_overlap_intervals_outer`、`bf_parse_region`
- 歧义提示：`bf_schema_candidates_for_width`、`bf_schema_width_ambiguous`
- 性能门槛：`moon run cmd/bench --target native -- --gate`（Bioframe 阈值 FAIL 时非零退出，CI 已接入）

## Squidpy 空间组学 API

BioSeqs 的 `sq_*` 空间组学层主要入口（squidpy 1.8 官方语义教学级对齐）：

- 空间邻域图：`sq_gr_spatial_neighbors`（`Knn(k)`/`Radius(r)`/`Delaunay` 三模式，`set_diag`/`with_distances`；Delaunay 为暴力空圆判定教学级）
- 中心性：`sq_gr_degree_centrality`、`sq_gr_closeness_centrality`（Wasserman-Faust）、`sq_gr_betweenness_centrality`（Brandes）、`sq_gr_clustering_coefficient`、`sq_gr_centrality_scores`（per cluster 平均）
- 邻域富集：`sq_gr_interaction_matrix`、`sq_gr_nhood_enrichment`（置换 z-score，LCG 确定性种子对齐官方 seed=42）
- 共现：`sq_gr_co_occurrence`（`_find_min_max` 距离支撑 + `_occur_prob` 条件概率，除零/NaN 归 0；`SqCoInt(n)`/`SqCoVals([...])` 两种 interval）
- Ripley：`sq_gr_ripley`（F/G/L 三模式，凸包面积 + PPP 拒绝采样 + `min(p, 1-p)` 折叠 p 值）
- 空间自相关：`sq_gr_spatial_autocorr`（Moran's I / Geary's C，行归一化 `transformation`、Cliff & Ord 解析方差 `pval_norm`、置换 `pval_sim`/`pval_z_sim`/`var_sim`、`sq_gr_fdr_bh` 多重校正）
- 图像：`sq_im_image`、`sq_im_calculate_image_features`（summary/histogram/texture 三族，GLCM Haralick 教学级）、`sq_im_segment`（阈值连通域分割，官方 Cellpose/StarDist 教学级近似声明）

## Muon 多模态 API

BioSeqs 的 `muon_*` 多模态层主要入口（muon main 官方源码对齐）：

- 蛋白：`muon_dsb_normalize`（DSB：log+背景扣除+standardize+GMM 去噪（1-D 2 分量 EM 教学级）+isotype PCA 白化回归+分位截断）、`muon_clr`（seurat/stoeckius/standard 三 flavor，axis=0/1）
- ATAC：`muon_atac_tfidf`（TF-IDF，log_tf/log_idf/log_tfidf 互斥校验，NaN→0）、`muon_atac_binarize`、`muon_atac_count_fragments`（10x fragments↔peak 重叠计数）、`muon_atac_fragment_lengths`、`muon_atac_nucleosome_signal`（mono/free 片段比）、`muon_atac_tss_enrichment`（±2000bp 中心/侧翼富集）
- 多视图因子：`muon_mofa_fit`（MOFA 教学级确定性 EM：ARD 先验 + 每 view 噪声方差 + 方差解释率；官方 mofapy2 为 SVI，教学级声明）

## cclib 量子化学解析 API

BioSeqs 的 `cclib_*` 量子化学层主要入口（cclib master 官方语义对齐）：

- 数据模型：`cclib_data_new`/`cclib_data_set_attributes`（natom 由 atomnos 派生）、`cclib_symbol`/`cclib_atomic_number`（Z 1..36）
- 日志解析：`cclib_gaussian_parse`（SCF Done/Standard orientation/Mulliken/Frequencies/IR Inten/MO energies/Zero-point correction）、`cclib_orca_parse`（FINAL SINGLE POINT ENERGY/CARTESIAN COORDINATES/MULLIKEN POPULATIONS）、`cclib_psi4_parse`（:: Total energy/Geometry/Mulliken Charges；psi4 教学级近似声明）
- 核性质：`cclib_nuclear_stoichiometry`（Hill 体系）、`cclib_nuclear_repulsion_energy`（Å→bohr，eV）、`cclib_nuclear_center_of_mass`、`cclib_nuclear_moment_of_inertia`、`cclib_nuclear_principal_moments`（Jacobi 特征分解，g_cm_2 单位换算）、`cclib_nuclear_rotational_constants`（GHz/cm^-1；最丰同位素质量表 Z 1..20，其余需传 atommasses）
- 热化学与输出：`cclib_thermo_zero_point_energy`（cm^-1→hartree）、`cclib_thermo_total_energy_0k`、`cclib_write_xyz`（官方 writexyz 对齐）

## PyEMMA/deeptime MSM API

BioSeqs 的 `msm_*` 马尔可夫态模型层主要入口（deeptime/PyEMMA 语义教学级对齐）：

- 特征分解：`msm_tica_fit`/`msm_tica_transform`（TICA：滞后协方差对 + 对称化广义特征问题，Jacobi 求解器教学级；特征值降序 + 时滞尺度）
- 计数：`msm_count_matrix`（sliding window）、`msm_count_matrix_symmetrized`
- 转移矩阵：`msm_transition_matrix_mle_reversible`（详平衡迭代缩放教学级）、`msm_stationary_distribution`（幂迭代）
- 分析：`msm_relaxation_timescales`（对称化特征值 + t=-lag/ln λ）、`msm_mfpt`（(I-Q)B=1 线性求解）、`msm_forward_committor`
- 粗粒化与检验：`msm_pcca`（教学级硬分配二分：主非平衡特征向量符号二分 + PCCA 粗粒化恒等式；官方 PCCA+ 软 membership 优化教学级声明）、`msm_ck_test`（T^k 预测 vs 经验 k-lag 计数，绝对偏差）

## NetworkX 图算法族 API

BioSeqs 的 `nx_*` 图算法层主要入口（NetworkX 3.7 官方语义对齐，邻接表/矩阵教学级输入）：

- 链接分析：`nx_pagerank`（alpha=0.85 默认、dangling 按 personalization 分配、L1 收敛判据 n·tol、不收敛返回 None）、`nx_hits`（authority/hub 幂迭代 L2 归一）
- 社区：`nx_label_propagation`（异步多数传播，tie 用确定性 LCG 打破对齐官方随机语义）、`nx_modularity`（Newman Q，含非边度惩罚项）
- 流与匹配：`nx_max_flow`（Edmonds-Karp BFS 增广，返回 (值, 残差)）、`nx_min_cut_source_set`（残差 BFS 恢复官方 minimum_cut 源侧集合）、`nx_bipartite_max_matching`（Kuhn 增广路径，与官方 Hopcroft-Karp 同最优值）
- 结构：`nx_topological_sort`（Kahn，环返回 None）、`nx_has_cycle`、`nx_is_bipartite`（BFS 二染色）

## ViennaRNA RNAfold API

BioSeqs 的 `rnafold_*` RNA 结构层主要入口（ViennaRNA 结构文法教学级对齐，Nussinov 计分模型）：

- `rnafold_nussinov_mfe`（GC=3/AU=2/GU=1、环长 ≥5、无假结 DP 最大分数；官方 Turner 最近邻能量模型教学级声明）
- `rnafold_nussinov_structure`（DP 回溯单条最优结构点对）
- `rnafold_pair_probs`（独立对 Boltzmann 近似配对概率；官方 RNAplfold McCaskill 配分函数教学级声明）

## primer3 最近邻 Tm API

BioSeqs 的 `primer3_nn_tm`（SantaLucia 1998 统一 NN 参数表 ΔH/ΔS + 起始/对称项 + 经典盐修正 `16.6 log10[Na+]`；官方 oligotm 的 Mg/dNTP/dMSO 修正教学级声明）。基础引物能力见 `primer3.mbt`（Wallace/salt Tm、hairpin/dimer、design_primers、amplicon）。

## phytools 性状演化 API

BioSeqs 的 `phytools_*` 性状演化层主要入口（教学级对齐）：

- 模拟：`phytools_sim_bm`（fastBM：子值=父值+N(0, σ²bl)）、`phytools_sim_ou`（OU 均值回归 θ + exp(−αbl) 衰减方差）
- 重建：`phytools_ancestral_ml`（加权邻居均值迭代，官方 fastAnc ML Felsenstein pruning 教学级声明）
- PGLS：`phytools_pgls`（GLS β=(X'V⁻¹X)⁻¹X'V⁻¹y，V 为 MRCA 共享深度；官方 phylolm 的 λ 变换教学级声明）

## deepTools computeMatrix API

BioSeqs 的 `deeptools_*` 信号矩阵层主要入口（deepTools 3.x 语义教学级对齐）：

- `deeptools_compute_matrix`（scale-regions：region body 重缩放 body_bins + 固定 flank_bins 上下游，逐 bin 均值聚合）
- `deeptools_profile`（per-bin mean/median 聚合，官方 plotProfile 数据层）
- `deeptools_row_order`（按行均值降序的 heatmap 排序）

## scVelo 动力学 API

BioSeqs 的 `scvelo_*` RNA 速度动力学层主要入口（scVelo 语义教学级对齐；基础 velocity/graph/pseudotime 见 `scanpy_velocity.mbt`）：

- `scvelo_steady_state_gamma`（官方两端分位最小二乘稳态拟合：按 spliced 排序上下 q_quantile 段各拟合 u=γs−r，残差小者胜）
- `scvelo_latent_time`（流势迭代时间排序；官方 dynamical latent time 教学级声明）
- `scvelo_terminal_states`（低速度汇端状态）

## ASE 分子模拟 API

BioSeqs 的 `ase_*` 分子模拟层主要入口（ASE 3.x 语义教学级对齐，`grad` 注入式能量面）：

- Atoms 数据层：`ase_atoms_new`（symbols/positions/cell/pbc，质量由 Z 1–20 教学表派生）、`ase_atoms_get_center_of_mass`（质权均值）、`ase_atoms_min_distance`、`ase_atoms_get_total_mass`
- 计算器：`ase_lennard_jones`（E=4ε[(σ/r)¹²−(σ/r)⁶]，截断 rc 官方默认 3σ 教学级声明）、`ase_morse`（D_e=5/alpha=1.36/r0=1.27 官方默认）
- 优化器：`ase_bfgs`（rank-2 逆 Hessian 更新 + 官方 maxstep=0.2 逐分量步长上限 + 曲率崩塌重置）、`ase_fire`（Bitzek 2006 官方默认 dt=0.1/maxstep=0.2/vmax=0.1/Nmin=5/finc=1.1/fexp=0.99/astart=0.1/fa=0.99；力向速度累积 + |v| 整体速率 cap + power 连续为正 Nmin 步后投影力方向；官方真 MD 时间单位教学级声明）
- NEB：`ase_neb_image_force`（弹簧力 k=0.1 沿简单差分切线 + 势力垂直分量投影）、`ase_neb_relax`（climbing image 倍乘切向力，Henkelman & Jonsson 2000；官方按真实能量排序鞍点教学级声明）
- MD：`ase_md_velocity_verlet_step/_run`（官方 `VelocityVerlet.step` 逐项：半步踢 p+=0.5·dt·f → 漂移 x+=dt·p/m → 力重算 → 二次半步踢，零力辛守恒）+ `ase_md_get_time`（nsteps·dt 官方）；`ase_md_langevin_step`（官方 `Langevin` Bussi–Parrinello Eq.23 传播子：updatevars c1=dt/2−dt²fr/8、c2=dt·fr/2−dt²fr²/8、c3/c5 噪声系数逐项，rnd_pos=c5·eta 与 rnd_vel=c3·xi−c4·eta 两半步共享、fixcm=true 质心校正 √(n/(n−1))〔官方 deprecated 语义逐字保持〕、教学确定性 RNG xorshift32+splitmix32——Box-Muller 对需独立均匀流，裸 LCG 仿射输出破坏独立性实测 std 4.26 教学级声明）、`ase_md_nvt_berendsen_step`（官方 `NVTBerendsen`：Berendsen 速度重标定 scl=√(1+(T/T_now−1)·dt/taut) 钳 [0.9,1.1]、先缩放后取力、fixcm 平均动量扣除）、`ase_md_thermalize_momenta`（官方 `_maxwellboltzmanndistribution`：p=xi·√(m·kB·T)、exact_temperature=true 精确重标定 3/2·N·kB·T）、`ase_md_force_temperature`（官方逐字：momenta×√(T_target/T_now)、0 K 起点升级拒绝）、`ase_md_stationary`（官方：减质心*速度* v0=Σp/Σm 非质心动量、preserve_temperature 重标定回原温）、`ase_md_kinetic_energy`/`ase_md_temperature`（2·Ekin/(3N·kB) 官方）；时间单位教学级声明（dt/friction 教学时间单位、kB 取官方 units.kB 值、力 eV/Å 对接 `ase_lennard_jones`/`ase_morse`）；官方 deprecated 的 MaxwellBoltzmannDistribution 与惯性张量版 ZeroRotation 不移植声明

## statsmodels 统计与 Bayesian MCMC API

BioSeqs 的 `sm_*` 统计层主要入口（statsmodels/pymc 语义教学级对齐）：

- OLS：`sm_ols_fit`（官方 `sm.OLS().fit()` 数据层：隐式 add_constant 前置、β=(X'X)⁻¹X'y、bse=√(s²·diag((X'X)⁻¹))、t 值、双侧 p/R²/adj R²/F 统计量；p 值与 conf_int 临界值用正态近似，官方精确 Student-t 教学级声明）、`sm_ols_conf_int`
- 时间序列：`sm_acf`（默认除以总方差的官方 `adjusted=False` 语义）、`sm_pacf`（Yule-Walker Durbin-Levinson 递归）、`sm_ljung_box`（Q=n(n+2)Σr²ₖ/(n−k)，Wilson-Hilferty χ² 近似教学级声明）、`sm_adfuller`（regression='c' OLS t 统计量 + MacKinnon 5%/1%/10% 临界值线性映射 p 值教学级声明）、`sm_autoreg_fit`（AutoReg 条件最小二乘）
- MCMC：`sm_metropolis_hastings`（对称随机游走 + log 空间接受，确定性 LCG+Box-Muller 替代 numpy RNG 教学级声明）、`sm_gibbs_bivariate_normal`（双变量标准正态共轭条件分布）、`sm_chain_mean`/`sm_chain_var`（收敛检查助手）
- 稳健协方差：`sm_ols_robust_cov`（官方 `OLSResults.cov_HC0/HC1/HC2/HC3` 逐字公式——White 1980 sandwich、HC1 的 n/(n−p) 校正、HC2/HC3 的 leverage h_ii 修正 + 官方 `cov_type='HAC'` Newey-West：Bartlett/uniform 核、Ω₀+Σw_l(Ω_l+Ω_l′) 对称化、use_correction 小样本校正 n/(n−k)；官方 get_robustcov_results 默认 HC1、robust 推断默认正态分布声明）
- ARIMA：`sm_arima_fit`（官方 `ARIMA(order=(p,d,q))` teaching port：trend 默认规则 d=0 常数/d>0 无、"regression with ARIMA errors" 规范、CSS 条件最小二乘 + Nelder-Mead〔官方 start_params 初始化器语义〕、AIC/BIC 用 CSS 伪似然声明）+`sm_arima_forecast`（差分尺度递归、未来残差期望 0、d 阶差分反演回原尺度）+`sm_arima_css_residuals`（条件残差递归助手）
- ARIMA 精确似然：`sm_arima_fit_exact` + `sm_arima_kalman_loglik`（官方 `ARIMA.fit(method='statespace')` 对齐：Harvey(1989) 状态空间表示 r=max(p,q+1)、T=companion 第一列 φ、R=[1,θ…]、平稳初始化 Lyapunov 迭代 P0=T P0 T′+σ²RR′（发散拒绝=官方 enforce_stationarity 效果、可逆性不 enforce 声明）、σ² 不集中进优化（官方 concentrate_scale=False）、近似 diffuse burn=k_diff=差分尺度似然恒等、CSS 解作 start_params、Nelder-Mead 替代官方 L-BFGS-B 声明、resid=单步 innovations、精确 llf/AIC/BIC）
- 状态空间：`sm_local_level_filter`（官方 `LocalLevel` 语义：局部水平模型 Kalman 预测-校正、approximate_diffuse 初始化 p0=1e6 声明）+ RTS smoother + `sm_local_level_em`（Shumway-Stoffer 闭式 EM：观测/状态方差 M 步含 J 增益交叉协方差项）
- GEE：`sm_gee_fit`（官方 `GEE` teaching port：Gaussian identity link、Independence/Exchangeable/AR1/Unstructured/Stationary/Nested 六种工作相关〔官方 cov_struct 类对应；Unstructured 按簇内位置对、Stationary 按 lag 深度从标准化残差乘积跨簇平均估计，教学级声明；AR1 官方 `_update_nogrid` 语义——全部簇内残差对按 time 距离 d 加权非线性最小二乘 min Σw(r_j1−a^d·r_j2)²、w∝1/var、var=(1−a^{2d})/(1−a²) 依赖当前 α，官方 bracket 收缩 + 黄金分割对齐官方 Brent、time 数组默认簇内位置〕、Nested 方差分量〔官方 `cov_struct.Nested`：簇内标准化残差积对 0/1 共享层级 design 的最小二乘、截断非负、active 列正规方程对齐官方截断 SVD、工作相关 c[ilabel]/scale、weights 官方未实现声明〕、块对角广义 LS 迭代 β=(ΣX′R⁻¹X)⁻¹ΣX′R⁻¹y、官方 offset/exposure（eta += offset+log(exposure)）/weights（case weights 进 solve 右端、外层 dmat 不带 w 官方约定；官方各结构 update 的 weights 支持现状原样复刻：Exchangeable/Unstructured 乘对积权重〔上游 numpy 广播有 bug、教学版按意图对称 w_a·w_b〕、Stationary 上游完全无 weights 处理保持未加权、AR1/Nested/GOR 官方 NotImplementedWarning 未加权）参数、加权 Pearson scale Σf·r²·N/(Σf·(N−p))、Liang-Zeger robust sandwich + naive 双协方差〔官方 `_covmat` 逐行对齐：meat 为簇级 score 外积 Σ(D′V⁻¹resid)(…)′〕、`cov_bc0=true` 的 Mancl-DeRouen 偏差缩减协方差〔官方 `_bc_covmat` 源码对齐：簇内 m×m 帽子矩阵 H=(V⁻¹D·cov_naive·D′)ᵀ、aresid=(I−H)⁻¹resid 先行再投影；单簇 sandwich 退化为 0 属官方行为〕；α 由簇内残差相关估计、无钳制（官方 update 从不钳 dep_params），工作协方差求解对齐官方 `covariance_matrix_solve`：Cholesky 尝试 → `cov_nearest` clipped PSD 投影（threshold 1e-2 起翻倍 20 次、Jacobi 特征值 clip）→ 对角兜底、GEE 无隐式截距列）
- GEE 族扩展：`sm_gee_fit_family`（Binomial logit / Poisson log / Gaussian identity 三族 × 六种工作相关；Gauss-Seidel 增量步 β += (ΣX′BR⁻¹BX)⁻¹ΣX′BR⁻¹r、B=diag(√V(μ))、r=(y−μ)/√V(μ)，官方 `params_niter=1` 语义；Binomial/Poisson 官方 scale=1 默认、Gaussian 加权 Pearson；independence IRLS 起步对齐官方 `first_dep_update` 指引；offset/exposure/weights/time/dep_data 全参数面；均值钳制保方差正声明）
- 全局优势比：`working=GlobalOddsRatio`（官方 `cov_struct.GlobalOddsRatio` 二值指示教学嫁接：2×2 表逆方差加权 log OR 池化 + 乘法更新 dep *= crude_or/expected_or、`get_eyy` 联合概率闭式 E[YY']−μμ′ 作完整工作协方差、仅 Binomial 族；官方裸 log 无平滑——零格观测表经 ln(0)/var=inf/0·inf=NaN 官方传播链使 crude OR 为 NaN、isfinite 重置将 dep_params 恒保持 1（完美关联数据的官方行为）、无 [0.01,100] 钳制——比值爆发由 solve 侧 PSD 投影恢复、get_eyy 裸闭式 or==1.0 精确分支）
- Score 检验：`sm_gee_score_test`（官方 `ParameterConstraint` + `_handle_constraint` 教学级：约束 Lβ=R 行空间正交分裂对齐官方全 SVD〔LLᵀ Jacobi 特征分解实现伪 SVD——分解恒可做无满行秩要求；rank-deficient L 的官方 param0 除零奇异值产生 inf/NaN 属上游未定义、教学版按官方意图修复为有效秩 r 的最小范数解 L⁺R、缩减空间 X·comp 取 p−r 维、df 返回有效秩 r（官方 rank-deficient 无有效 df 语义）〕、缩减空间拟合 + offset 增量 X·param0、全变换空间 score/ncov1/cmat 分块 score_cov = B22 − A12′A11⁻¹B12 − B12′A11⁻¹A12 + A12′(A11⁻¹B11)(A11⁻¹A12)、χ² p 值为精确上尾 1−chi2.cdf（正则化上不完全 gamma：级数 + Lentz 连分数收敛 1e-12，复用 tradeseq_adv_chi_square_q；Wilson-Hilferty 近似已清除——df=2 时 sf=exp(−stat/2) 指数恒等式机器精度成立）、支持全部七种工作结构——关联状态经结果对象传递（alpha_pos/alpha_lag/vcomp/nest_scale 字段，镜像官方 cov_struct 实例的 cov_struct_save/restore 语义）：GOR 需 Binomial 族、Nested 需 dep_data 标签参数；q=p 时缩减空间零列（官方缩减 exog 同为空）拒绝）
- QIC：`sm_gee_qic`（Pan 2001：Wedderburn 准似然数值梯形积分 QL=Σ∫(y−t)/V(t)dt〔官方默认 n_step=1000〕+ QIC=−2QL+2·trace(Ω⁻¹V̂ᴿ) + QICu=−2QL+2p；仅同数据跨模型 QIC 差值有意义声明）
