# TB 参数文献包（§七·五 扩展 5 族）

**位置**：`observer_quantum_geometry/data/tb_params/`

| 文件 | 用途 |
|------|------|
| `tb_params_literature_extension.csv` | 机器可读参数行（含 DOI + 本地 PDF 相对路径） |
| `tb_machine_recommended_scales.json` | 判据机器建议能量标度（单 `t` 映射） |
| `literature_pdfs/` | 已下载 open-access PDF（10 个） |

---

## 已下载 PDF（本地）

| 文件 | 材料 / 内容 |
|------|-------------|
| `npj_2025_1T_TaS2_flatband_TB.pdf` | 1T-TaS₂/TaSe₂ 无 CDW 三轨道 TB（Table 1） |
| `arxiv_1803.00999_1T_TaS2_TB.pdf` | 1T-TaS₂ Smith/Rossnagel 型 TB（Table S1） |
| `arxiv_1505.02207_1T_TiSe2_TB.pdf` | 1T-TiSe₂ 双带三角 Hubbard 模型 |
| `arxiv_2308.15541_TiSe2_3orbital.pdf` | 1T-TiSe₂ 三轨道最小模型（数值表） |
| `arxiv_1711.09269_2H_NbSe2_TB.pdf` | 2H-NbSe₂ 单带 3NN（Suppl. TB） |
| `arxiv_1406.6234_2H_TaS2_SC.pdf` | 2H-TaS₂ 双轨道 + SC 共存 |
| `HKU_extended_Hubbard_2H_TMD.pdf` | 2H-TMD FLEX 简化色散（TaS₂ t₁,t₂,t₃） |
| `arxiv_1404.0618_phosphorene_TB.pdf` | 磷烯 GW-TB Table I |
| `Bistritzer_MacDonald_2011_moire.pdf` | 魔角石墨烯 continuum（w=110 meV） |
| `arxiv_1005.1682_Bi2Se3_TI_model.pdf` | Bi₂Se₃/Bi₂Te₃ 微观 k·p Table IV |
| `arxiv_0912.5454_TI.pdf` | Bi₂Se₃ TI 早期（Zhang 系，正式版） |
| `arxiv_0912.5454_TI_early.pdf` | Bi₂Se₃ TI 早期（Zhang 系，early 版） |
| `arxiv_2406.18645_Dalal_TaS2_SM_appendices.pdf` | Dalal SM appendices（Appendix D：cluster 态构造——CDW SoD 复现用） |

**未下到 PDF**（参数已写入 CSV）：Zhang *Science* 2009 Bi₂Se₃ 拟合（DOI 10.1126/science.1173299，出版社 403）——数值见 CSV `Zhang_fitted_2009` 行。

---

## 判据机器怎么用（单 `t` 三角格）

现有脚本（如 `triangular_D(L,t=1)`）只有**各向同性单 hopping**。文献多是**多参数 / 多轨道**。建议：

1. **能量标度**：取文献 **最近邻 \|t₁\|** 作为物理 `t`（eV），代入 `U_QQ(t)` 再换算 eV。
2. **次近邻比值**（你们笔记「0.37」）：
   - **2H-NbSe₂（Colli）**：|t₃|/|t₁| = 2.5/5.6 ≈ **0.45**（不是 0.37）。
   - **2H-TaS₂（HKU FLEX）**：t₁/|t₂| = **0.16**（t₂ 作单位）。
   - 若判据机只接受单 `t`：先用 **t = |t₁|**；0.37 当作**内部测试比**时需注明与哪篇文献对应——当前包**未找到** 0.37 的标准文献出处，建议用上表或改扫 0.16–0.45。
3. **磷烯**：应用 `exp_material_*` 的**各向异性方格**扩展（t_x=t₁, t_y≈|t₂| 方向定义见 Rudenko PRB 89）。
4. **魔角石墨烯**：BM 模型**不是**单 TB hopping；用 `w`、θ_m1、α 作 **平带档** 对照，勿硬塞进 `triangular_D`。
5. **Bi₂Se₃/Te₃**：4×4 k·p，不是 tight-binding 跳迁；SOC 扫描用 `M₀,A₀,M₂` 表，需单独脚本（连续模型）。

---

## 各材料主引用（核对用）

### 1T-TaS₂ / 1T-TiSe₂（三角 CDW）

- Dalal et al., npj Quantum Mater. **10**, 47 (2025). DOI **10.1038/s41535-025-00747-6** — t₁…t₄, a=3.36 Å（同时写 1T-TaSe₂）。
- 备选：arXiv:**1803.00999** — t₀=-0.1046, t₂=-0.3701 eV。

### 2H-NbSe₂ / 2H-TaS₂（CDW+SC）

- NbSe₂：arXiv:**1711.09269** — (t₁,t₂,t₃,μ)=(5.6,11.9,2.5,-9.4) meV, a=3.45 Å；Tc≈7.2 K。
- TaS₂ SC：arXiv:**1406.6234** — 双轨道 t_ddσ=50 t_ddπ；Tc 薄片 ~0.5–2.2 K。
- TaS₂ FLEX：HKU thesis PDF — t₁:t₂:t₃ = 0.16:-1:-0.068。

### 磷烯

- Rudenko & Katsnelson, PRB **89**, 201408 (2014). arXiv:**1404.0618** — t₁=-1.220, t₂=3.665 eV。

### 魔角石墨烯

- Bistritzer & MacDonald, PNAS **108**, 12233 (2011). DOI **10.1073/pnas.1108174108** — w≈110 meV, θ_m1≈1.05°。

### Bi₂Se₃ / Bi₂Te₃

- Zhang et al., Science **325**, 178 (2009). DOI **10.1126/science.1173299** — M=0.28 eV, A₁=2.2 eV·Å, …
- Liu, Qi, Zhang et al., PRB **82**, 045122 (2010). arXiv:**1005.1682** — Table IV 微观参数。

---

*生成：2026-12-23；与 `tb_params_literature_extension.csv` 同步。*