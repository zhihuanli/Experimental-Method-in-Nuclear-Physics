# 学习资料与实例

按章节列出补充实例与参考文献。作业题目见[课程作业](coursework.md)，ROOT 基础操作见[编程与 ROOT 入门](programming.md)。

## 第一章：射线与物质的相互作用

### 实例

- [Gamma Spectrum Features](chapt1/ref/Gamma_Spectrum_Features.pdf)：γ 能谱中常见结构的图示。

### 参考文献

1. B. Davin et al., “[LASSA: a large area silicon strip array for isotopic identification of charged particles](chapt1/ref/LASSA_telescope.pdf),” *Nucl. Instrum. Methods A* **473**, 302–318 (2001).
2. M. S. Wallace et al., “[The high resolution array (HiRA) for rare isotope beam experiments](chapt1/ref/HIRA_telescope.pdf),” *Nucl. Instrum. Methods A* **583**, 302–312 (2007).
3. S. Takeuchi et al., “[DALI2: A NaI(Tl) detector array for measurements of γ rays from fast nuclei](chapt1/ref/DALI_array.pdf),” *Nucl. Instrum. Methods A* **763**, 596–603 (2014).
4. F. M. Marqués et al., “[Detection of neutron clusters](chapt1/ref/PhysRevC.65.044006_Detection_of_neutron_clusters.pdf),” *Phys. Rev. C* **65**, 044006 (2002).
5. F. M. Marqués et al., “[On the possible detection of 4n events in the breakup of 14Be](chapt1/ref/On_the_possible_detection_of_4n_events_in_the_breakup_of_14Be.pdf),” arXiv:nucl-ex/0504009 (2005).
6. K. Kisamori et al., “[Candidate Resonant Tetraneutron State Populated by the ⁴He(⁸He,⁸Be) Reaction](chapt1/ref/PhysRevLett.116.052501.pdf),” *Phys. Rev. Lett.* **116**, 052501 (2016).
7. M. Duer et al., “[Observation of a correlated free four-neutron system](chapt1/ref/s41586-022-04827-6.pdf),” *Nature* **606**, 678–682 (2022).

## 第二章：放射性测量中的统计学

### 统计方法与拟合实例

**统计过程与计数**

- [源和本底测量时间的分配](chapt2/source_background.html)

**拟合教程**

建议在学习参数估计后阅读。保留 least squares、unbinned / binned ML、extended ML 等方法的介绍与实际拟合，公式和误差处理与课堂讲义衔接。两本教程均可切换 PyROOT / ROOT C++，每个例子提供运行代码、实际结果和图。

两份教程的 signal + background 部分共用讲义中的 **600 个事件**：在 2.6–3.8 GeV 内联合拟合信号数、本底数、峰位、峰宽和本底尺度。[下载 ROOT C++ 宏和讲义数据](chapt2/fitting_tutorials.zip)。

1. [ROOT Fit：从数据、模型到参数与误差](chapt2/ROOT_Fit_Tutorial.html)：从标定点的 weighted least squares、Gaussian 单峰与少计数比较入手，再用讲义数据做 extended binned ML；学习 bin 积分、空 bin、峰面积、协方差、HESSE / MINOS 与结果检查。
2. [RooFit：从 PDF 到组合模型与 likelihood](chapt2/RooFit%20mini%20tutorial.html)：从 PDF、likelihood 和参数估计入手；用同一批讲义数据实际运行 unbinned / binned、形状 / extended ML，说明 multinomial 与 Poisson 的衔接，并保留寿命拟合、profile、simultaneous fit 和 toy 验证。

常规 ROOT Fit 用 `TF1` 直接描述 histogram 或 graph 的拟合函数；RooFit 用 PDF、组分与数据集组织概率模型。区别主要在模型组织方式，不是分别对应 least squares 和 maximum likelihood。

**专题查阅**

- [少计数与高计数样本中的 likelihood / least-squares 比较](chapt2/ML_fit.html)：用同一寿命样本实际比较 unbinned ML、binned Poisson ML 与 least squares，说明分箱、空 bin 和高统计时的变化。
- [加权拟合与拟合结果的误差传播](chapt2/linearfit_error%20band.html)：由六个测量点完成直线拟合，逐项计算参数协方差、指定位置的拟合值误差及误差带。

### 参考文献

1. K. Morita et al., “[New Result in the Production and Decay of an Isotope, ²⁷⁸113, of the 113th Element](chapt2/ref/JPSJ103201.pdf),” *J. Phys. Soc. Jpn.* **81**, 103201 (2012). 少计数事件与本底概率。
2. D. S. Ahn et al., “[Location of the Neutron Dripline at Fluorine and Neon](chapt2/ref/PhysRevLett.123.212501.pdf),” *Phys. Rev. Lett.* **123**, 212501 (2019). 未观测到事件时的统计推断。
3. C. B. Hinke et al., “[Superallowed Gamow–Teller decay of the doubly magic nucleus ¹⁰⁰Sn](chapt2/ref/Nature_11116.pdf),” *Nature* **486**, 341–345 (2012). 衰变数据的参数估计。
4. T. Zheng et al., “[Study of halo structure of ¹⁶C from reaction cross section measurement](chapt2/ref/NPA709.103.16C_halo.pdf),” *Nucl. Phys. A* **709**, 103–118 (2002). 截面测量与系统误差。

## 第三章：探测器信号的一般特征

- [探测器电流与 RC 电路的输出脉冲](chapt3/time_constant_RC.html)

## 第四章：气体探测器

### 栅极电离室（GIC）

1. [信号形成与模拟](chapter4/GIC/GIC_simulation.html)：α 径迹、感应电流与电荷、前放响应、能量—角度关联与波形累积图。
2. [实验波形、成型与物理量提取](chapter4/GIC/Experimental_Data_Analysis.html)：原始与滤波波形、成型与定时、阴极—阳极关联、角度选择及实验—模拟比较。

### 延迟线平行板雪崩计数器（PPAC）

[气体探测器的感应信号与位置读出](chapter4/PPAC/Delay_Line_PPAC_time_domain.html)

以 [100 mm × 100 mm PPAC](https://doi.org/10.1016/S0168-9002%2801%2900804-X) 为例，从各条感应电流推导延迟线两端的时间差与电荷重心的关系。通过[均匀照射](chapter4/PPAC/Delay_Line_PPAC_time_domain.html#unit9)分析气隙与电荷共享对位置均匀性的影响，用 [mask 和定点扫描](chapter4/PPAC/Delay_Line_PPAC_time_domain.html#unit10)测量位置分辨。

### 参考文献

1. A. Göök et al., “[Application of the Shockley–Ramo theorem on the grid inefficiency of Frisch grid ionization chambers](https://doi.org/10.1016/j.nima.2011.10.052),” *Nucl. Instrum. Methods A* **664**, 289–293 (2012).
2. J. Liu et al., “[The impacts of the ballistic deficit and electron attachment on the pulse shapes of the Frisch-grid ionization chamber](https://doi.org/10.1016/j.nima.2021.165751),” *Nucl. Instrum. Methods A* **1014**, 165751 (2021).
3. J. Liu et al., “[Improved method to measure the electron drift velocity using the Frisch-grid ionization chamber](https://doi.org/10.1016/j.nima.2021.165363),” *Nucl. Instrum. Methods A* **1004**, 165363 (2021).
4. J. Liu et al., “[Research on the electron attachment of oxygen using a Frisch-grid ionization chamber](https://doi.org/10.1016/j.nima.2021.165669),” *Nucl. Instrum. Methods A* **1013**, 165669 (2021).
5. H. Kumagai et al., “[Delay-line PPAC for high-energy light ions](https://doi.org/10.1016/S0168-9002%2801%2900804-X),” *Nucl. Instrum. Methods A* **470**, 562–570 (2001).
6. H. Kumagai et al., “[Development of Parallel Plate Avalanche Counter (PPAC) for BigRIPS fragment separator](chapter4/ref/PPAC.pdf),” *Nucl. Instrum. Methods B* **317**, 717–727 (2013).

## 后续课程

- [核物理实验数据处理课程](https://zhihuanli.github.io/Experimental-Data-Analysis-Course/)
