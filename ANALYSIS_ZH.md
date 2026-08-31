# Run12 Cu+Au 转换光子 `Nincl/Ntag` 分析审计

## 1. 结论摘要

当前结果不理想并不只是“拟合函数选得不好”。结合后续确认，本轮优先关注后处理宏 `dzed_11cuts_5cent.C` 中的 yield extraction；生产宏 `get_Ntag_uncorr_cut*.C` 的修改由分析者另行处理。最相关的两个问题是：

1. **前景与混合事件使用了不同的 EMCal 能量定义。** 同事件 cluster 使用 `GetE()`，混合事件 cluster 使用 `GetEcore()`。这会让混合背景的质量形状与前景不匹配，而后续用一个线性函数修正 `FG/BG` 不能可靠补偿这种物理量定义上的差异。
2. **`Nincl` 实际上是低质量 unlike-sign 前景对的积分，没有减组合背景。** 生产宏虽然填写了 `bg2d_eemass...`，产额宏却完全没有读取它。尤其在中心碰撞和低 \(p_T\) 区，这会把随机对、Dalitz 对和误鉴别都算成 inclusive conversion photon。
此外，当前 `Ntag` 的统计误差漏掉了混合背景归一化和残余背景拟合的不确定度；`Nincl/Ntag` 又把高度相关的分子分母当作独立量。这会使中心值不稳的同时，误差条通常还偏小。

固定长度数组、centrality 边界和刻意采用的两种 conversion momentum 定义经分析者确认暂不纳入本轮修改范围；它们保留在文档中只作为将来的工程性检查，不作为当前结果不佳的判断依据。

## 2. 分析量与代码实际计算的量

理想的 tagging double ratio 方法中，对每个 conversion-photon \(p_T\) bin 应有：

- \(N_{incl}\)：经组合背景扣除、conversion selection 与效率定义明确的 inclusive conversion-photon yield；
- \(N_{tag}\)：同一批 conversion photons 中，与 EMCal photon 组成 \(\pi^0\) 峰的 yield；
- 两者使用**完全相同**的 conversion photon 定义和 \(p_T\) 分箱。

当前生产宏把 `fg2d_eemass` 的横轴填为 DC 顶点假设下的 \(m_{ee}\)，纵轴填为同一个 DC 四动量和的 \(p_T\)。`eeg` 的横轴却用 conversion-radius 重建后的 `p_A1+p_A2` 再加 cluster photon，而纵轴仍是 DC 四动量和的 `Pt_AA`。因此纵轴作为 tagging photon 的 \(p_T\) 是合理的，但 **质量和分箱所使用的 conversion 四动量并非同一个定义**。至少应做 closure：比较 `convPhoton_AA.Pt()` 与 `(p_A1+p_A2).Pt()` 的二维分布及其对峰位/宽度的影响，并在前景和背景中统一定义。

## 3. 逐项问题审计

### P0：会使结果错误或不可重复的问题

#### 3.1 前景 `GetE()`、背景 `GetEcore()` 不一致

同事件 photon 取 `myclust_A.GetE()`，混合事件却取 `myclust_B.GetEcore()`。阈值变量名虽然叫 `ecore_cut`，但前景实际按 `GetE()` 过阈值。这会同时改变：

- photon selection efficiency；
- \(m_{ee\gamma}\) 峰和连续背景的横轴尺度；
- FG/BG sideband ratio 的斜率；
- 0.99/1.01 energy-scale variation 的物理含义。

**修正：** nominal 前景和混合背景都选用同一量（通常若 cut 定义为 Ecore，就都用 `GetEcore()`），同一量既用于 cut 也用于四动量。输出 QA histogram `GetE/GetEcore`、sector、centrality 和 run dependence。修正后应看到 sideband 的 FG/BG 更接近平坦，而不是依赖经验线性残余修正。

#### 3.2 `Nincl` 未扣除任何背景

这是一个 **`dzed_11cuts_5cent.C` 后处理阶段的问题**，不是说 `get_Ntag_uncorr_cut*.C` 没有生成 ee mixed-event histogram。生产宏已经填写并写出了 `bg2d_eemass...`；但是后处理的 `read_hist()` 只读 `fg2d_eemass`，而名为 `scale_bg()` 的函数只是克隆前景并积分 \(0.01<m_{ee}<0.15\) GeV，没有读取、归一化或扣除已经存在的 `bg2d_eemass`。因此当前最终 ratio 的分子更准确地说是 `N_US(low mass)`，而不是 `dzed_11cuts_5cent.C` 中经组合背景扣除的 conversion-photon yield。

换言之，问题横跨两个阶段，但需要补上的动作位于后处理阶段：生产阶段提供 BG，后处理阶段没有使用它。至于是否必须扣除，要由 ee mass spectrum 中该窗口内的纯度决定；若已有独立证据证明 conversion selection 后背景可忽略，则可将不扣背景作为有依据的近似，否则应至少把扣除前后差异作为系统检查。

**修正与验证：**

1. 同时保存 unlike-sign、like-sign 和 mixed-event mass spectra；
2. 混合事件至少按 centrality、\(z_{vtx}\)、run/磁场/探测器状态分池；
3. 在无 conversion signal 的控制区归一化 mixed-event US，或用 \(2\sqrt{N_{++}N_{--}}\) 做独立交叉检查；
4. 画 `FG`、scaled `BG`、`FG-BG`，并扫描归一化窗；
5. 对 conversion yield 使用与真实 conversion 峰定义一致的窄窗/模板，而不是默认把 10--150 MeV 的所有前景对都算入。

注意：生产宏的 mixed-`ee` 目前只为 `ievent_A <= 100000` 生成，而前景遍历全部事件。形状分析可以归一化，但会造成背景统计受限且 run coverage 不同；更稳妥的做法是为全部事件使用固定 pool depth，并记录每个 A event 实际混合次数。

#### 3.3 固定数组长度（已检查，当前不处理）

`real_A` 等数组长度为 40，而循环上限是输入 tree 的 `ntrack_A`，写入没有 `nreal_A < 40` 保护。分析者已经检查实际数据中长度 40 足够，因此本项不作为当前异常的来源，也不纳入近期修改。

**修正：** 改用 `std::vector<int>` 并 `reserve(ntrack_A)`；删除未使用的 `all_A`/`ghost_A`，或同样改为 vector。为 QA 保存每事件 `ntrack`、通过 electron-ID 数、ghost 数和 conversion pair 数，并用 AddressSanitizer 在小样本运行一次。

#### 3.4 边界 centrality（当前不处理）

事件 cut 接受 `cent_A == 0`，但分箱从 `cent_A > 0` 开始。该事件随后会通过负下标访问 histogram。应统一为拒绝 `cent <= 0`，或明确把 0 放进第一 bin，并在 histogram 访问前断言 `0 <= icent < centbin`。

### P1：显著偏置峰重建/产额的问题

#### 3.5 conversion 四动量定义（刻意设计，保持不变）

`m_ee`、inclusive \(p_T\) 和 tagging \(p_T\) 来自原始 DC momentum；`m_eeg` 中的电子四动量则来自 conversion-radius reconstruction。分析者确认这是刻意的物理设计，因此本轮保持不变。

若将来需要验证这一设计，可定义一个统一 `TLorentzVector conversionPhoton` 的 alternative analysis，并用于：

- inclusive mass QA；
- denominator \(p_T\)；
- numerator 的 `conversionPhoton + emcPhoton`；
- same-event 和 mixed-event 的所有对应填充。

当前 nominal analysis 不要求改变该设计；alternative analysis 只用于用 simulation/embedding 量化迁移和响应差异。

#### 3.6 混合事件只按较宽的 centrality/vertex 邻近条件选择

`|cent_A-cent_B|<5` 和 `|z_A-z_B|<2.5 cm` 未必足以描述 Cu+Au 中强烈依赖 multiplicity、vertex、sector 和 run dead map 的组合背景。代码还从 `A+10` 向后顺序寻找事件，不是维护独立 pool；若 tree 按 run/time 排序，可能引入局部 detector 状态相关性。

**建议：** 用离散 event pools（例如 5% centrality、2 cm vertex，并按 run group），从 pool 中随机/轮转混合；排除同一 event；记录 pool occupancy 和每事件混合权重。把 mixing granularity 的变化作为系统误差。

#### 3.7 mixed cluster 的方向定义应做 closure

背景 cluster 方向用 event B 的 vertex 构造，然后与 event A conversion 合并。这是常见做法之一，但有限 vertex-bin 宽度会改变 opening-angle 和 mass shape。应比较：

- 使用各自 vertex；
- 将 B cluster 的 calorimeter position 指向 A vertex；
- 更细 vertex pools。

最终选取能在同一事件无峰 sideband 和 full detector simulation closure 中描述背景的方法。

#### 3.8 photon 与 electron-cluster veto 不对称

前景显式排除 `cluster ID == electron emcid`，混合背景没有也不需要同一 event 的 ID veto。但该 veto 还不足以处理 shower sharing、相邻 tower、conversion electron bremsstrahlung 及 cluster-track matching。它们会在前景产生 mixed-event 不包含的相关背景，尤其低质量区域。

应扫描 electron-cluster 的 \(\Delta\phi/\Delta z\)、tower distance、shared energy veto，并以 simulation 和数据 sideband 确定相关背景模板，而不是假定所有残余都是一次函数。

### P1：当前 yield extraction 的统计问题

#### 3.9 sideband scale 的不确定度丢失

背景 scale 是两个积分的比值。`TH1::Scale(s)` 只缩放原 histogram 的 bin error，并不会自动加入 \(s\) 自身的不确定度。随后 `Ntag` error 只计算 `sqrt(FGerr²+BGerr²)`，还漏掉：

- sideband normalization factor 的误差；
- ratio-fit 参数协方差对 signal-window residual 的误差；
- 同一个 FG/BG 同时用于 scale、fit、signal integral 导致的协方差。

**建议：** 首选 simultaneously fit FG 与 mixed BG（或以带约束 nuisance parameter 的 binned likelihood）；最低限度也应用 toys/bootstrap：Poisson fluctuate 原始 FG/BG bins，重新求 scale、重新拟合、重新积分，使用 toy yield 分布给统计误差和偏差。

#### 3.10 `Nincl/Ntag` 的独立误差传播不成立

每个 tagged conversion photon 同时属于 inclusive sample，分子分母正相关。当前公式将二者当独立量相加，且 numerator/denominator 的背景又共享 conversion candidates。应使用 event-level bootstrap/jackknife 或保留 candidate/event ID 后构造 covariance；最终传播式包含

\[
\mathrm{Var}(A/B)=\frac{\mathrm{Var}(A)}{B^2}
+\frac{A^2\mathrm{Var}(B)}{B^4}
-\frac{2A\,\mathrm{Cov}(A,B)}{B^3}.
\]

#### 3.11 ratio-fit 的做法不够稳健

流程先在 0.20--0.43 GeV 将 BG 归一到 FG，然后只在约 0.18--0.40 GeV 的有效非拒绝区拟合 `FG/scaledBG` 的直线，再把 `(fit-1)*BG` 当作 signal-window residual。这存在几项风险：

- 归一化区和 fit 区不同；
- 0.18--0.20 GeV 紧贴 signal window，可能有 peak tail；
- 直线参数在低统计 bin 中可能由极少数 ratio 点主导；
- BG 或 FG 为零的 ratio bin 被人为设为 `0 +/- 1`，仍可能参与拟合；
- 重复拟合五次不能替代 fit-status/covariance/边界检查。

建议直接拟合 FG：`alpha * mixed_template + correlated_background + pi0_signal`。signal 可用 embedding/GEANT 模板或 Crystal-Ball/Gaussian-with-tail；相关背景模型用 sideband 和 cut variations 约束。必须保存 fit status、\(\chi^2/ndf\) 或 likelihood、pull、参数协方差和 window fraction。

需要强调的是，**求 `FG/scaled_BG` 后拟合在概念上是合理的背景修正方法，并非原则性错误**。若 mixed-event background 已经正确描述组合背景形状，可写成

\[
F(m)=S_{\pi^0}(m)+R(m)B(m),
\]

其中 \(B\) 是归一化后的 mixed background，\(R(m)\) 是同事件相关背景相对 mixed background 的平滑修正。在排除 pi0 peak 后拟合 \(F/B\) 得到 \(R\)，再在 signal window 中计算 \(F-RB\)，与当前代码的中心值公式在代数上等价。因此，在以下条件同时成立时，现有方法可以给出大体可靠的 counting yield：

1. mixed BG 在 sideband 中与 FG 形状相近，ratio 平滑且没有未建模结构；
2. BG 每个拟合 bin 的统计量足够高，不出现大量零 bin；
3. pi0 peak 及其 tails 被完整排除，拟合区没有其他共振或强相关背景；
4. 常数、一次和二次等合理的 \(R(m)\) 选择给出相容产额；
5. 改变 normalization、fit 和 signal windows 后产额稳定；
6. toys 或 embedding closure 表明该流程能无偏地取回已知输入 yield。

更新后的 `dzed_11cuts_5cent.C` 保留 ratio 方法作为 extraction strategy，并已加入一阶/二阶 residual fit 和四个 normalization windows 的运行参数；只用 FG、BG 和 ratio error 均为正的点构造拟合图，统一 TF1 与实际拟合范围，删除无条件五次重复拟合，并检查 fit status。计数误差还传播了 fitted polynomial 的 covariance。direct-template fit、完整 toy/closure 以及 normalization/fit 间更完整的相关性仍可作为后续交叉检查。

因此，对“当前计数及拟合是否大体可靠”的回答是：**物理思路大体合理，当前代码得到的中心值可作为 preliminary estimate；但在完成 fit-quality、window stability 和 closure 检查之前，不足以作为最终可靠产额，尤其不能直接相信当前误差条。**

### P2：稳健性与可解释性

#### 3.12 固定质量窗不能替代 peak calibration

所有 \(p_T\)、centrality 和 cut 默认使用 0.09--0.18 GeV。energy-scale cuts 0.99/1.01 本来就会移动峰；不同 sector、run 和 occupancy 也会移动/展宽。固定窗会把 peak-position/resolution 变化误认为 yield 系统误差。

每个可合并的 \(p_T\)-centrality bin 应先得到 peak mean、sigma 和 tail；低统计 bin 可用 simultaneous fit，共享或平滑约束 resolution。推荐报告：

- mean 与 PDG \(m_{\pi^0}\) 的偏差；
- sigma 随 \(p_T\)、centrality、sector、run 的变化；
- 窗内 signal fraction 及其 correction；
- fit yield 与 sideband-counting yield 的 closure。

#### 3.13 `SetRangeUser` 分片存在 bin-edge 歧义

逐个 \(p_T\) bin 用 `SetRangeUser(pt_lo, pt_hi)` 后 `ProjectionX()`。当边界恰落在 histogram bin edge 时，ROOT axis range 语义容易让相邻 analysis bins 重叠或遗漏边界 bin。应显式计算 `FindFixBin(lo+eps)`、`FindFixBin(hi-eps)`，把 bin index 传给 `ProjectionX(..., firstY, lastY, "e")`，并验证所有 slice 的和等于母 histogram 在总范围内的积分。

#### 3.14 event normalization 未实现

后处理里 `nevents=1.0`，所以画出的 `dN/dpT` 实际是 counts/bin width。对 ratio，若分子分母确实来自完全相同事件样本，该因子会抵消；但当前 mixed background coverage、cut merge 或失败 job 都可能破坏抵消。应从每个产出文件的 event counter 汇总每个 centrality/run 的 analyzed events，并保存 merge manifest。

#### 3.15 输入和校准文件缺少 fail-fast 检查

ROOT 文件只检查 pointer，没有 `IsZombie()`；tree/branch 未判空；dead map 文件若打不开会静默保留全零 map；sector/y/z 也没有完整范围检查。任何一个问题都会产生“能跑完但峰不对”的结果。所有外部 calibration 应输出路径、checksum/version，并在缺失或 index 越界时立即失败。

## 4. 对现有图的正确解读方式

仓库里的图已经覆盖 FG/BG、FG/BG ratio、subtracted counts 和最终 ratio，但缺少判断 extraction 是否可信所必需的信息。仅凭能看到 \(\pi^0\) 附近有凸起，不能证明 yield 无偏。

每个 \(p_T\)-centrality bin 建议制作统一的四联图：

1. **原始 FG 与未缩放 mixed BG**，标明 entries 和实际 mixing depth；
2. **scaled BG 与 FG**，标出 normalization/fit/signal windows；
3. **FG/BG 与 fit pull**，屏蔽无效 ratio bins；
4. **FG - total background**，叠加 signal model，显示 mean、sigma、S、B、S/B、significance、fit status。

还应把 `icut` variations 画成相对 nominal 的 \(Nincl\)、\(Ntag\)、ratio 三张图。只看最终 ratio 会掩盖“分子和分母同时向错误方向变化而恰好抵消”的情况。

## 5. 推荐的重分析顺序

### 阶段 A：最小修复与数据完整性

1. `real_A` 等改为 vector，加入 centrality、ROOT input、dead-map 的检查。
2. 前景/背景统一 `GetEcore()`（或统一选择的 calibrated energy）。
3. 对全部 A events 建 event pools；输出实际 mixing depth。
4. 统一 conversion 四动量定义，增加 DC-vs-conversion-reco QA。
5. 用小样本运行 ASan，再对一个 run 重做全部 QA。

**通过标准：** 无越界/NaN；slice 积分守恒；同一无峰 sideband 中 FG/scaledBG pull 与 0 相容；不同 mixing depth 给出一致结果。

### 阶段 B：分别验证 `Nincl` 与 `Ntag`

1. `Nincl`：US mixed-event subtraction，并以 like-sign 验证；扫描 conversion mass、Rpair、dphi 和 dzed cuts。
2. `Ntag`：统一能量后用 signal+background simultaneous fit；比较 template-fit 与 counting。
3. 用 embedding 注入已知 conversion photon/\(\pi^0\) spectrum，跑完整链得到 reco/truth closure。
4. 在 sector、run group、centrality、vertex 子样本中检查 peak mean/sigma 和 yield stability。

**通过标准：** embedding 中 pull mean 约为 0、width 约为 1；数据子样本在预期系统误差内一致；peak mean 的能标趋势可解释。

### 阶段 C：ratio 与系统误差

1. 用 event bootstrap 同时重复 numerator 和 denominator extraction，取得 covariance。
2. 系统 variation 每次都完整重做 background normalization、fit 和 window correction。
3. 把 cut variation 分为 tracking/eID、conversion reconstruction、EMCal photon、mixing、signal/background model，而不是把所有 cut 的最大差简单相加。
4. 先报告 raw `Nincl`、raw `Ntag`、raw ratio；再单独应用 efficiency/acceptance/purity correction，保留完整定义。

## 6. 最值得立即进行的诊断实验

若计算资源有限，以下四个实验最能定位问题来源：

1. **能量定义 A/B test：** 只把前景 `GetE()` 改成 `GetEcore()` 重做一个 run。若 peak/sideband ratio 明显改善，说明当前 background mismatch 是主因。
2. **inclusive subtraction test：** 对同一 run 画各 centrality 的 ee FG、mixed US、like-sign 和两种扣除后的 yield。若中心度依赖显著变化，当前 `Nincl` 污染是主因。
3. **array safety test：** 记录通过 single cut 的最大 track 数，并用 ASan 跑中心事件。只要最大值超过 40，现有生产结果就应视为可能损坏并重做。
4. **closure test：** 以已知输入 \(\pi^0\) 的 simulation/embedding 贯穿 production、merge、slice、fit、ratio。没有 end-to-end closure，不应靠数据中“看起来像峰”来调 extraction。

## 7. 建议保存的最小 provenance

每个最终点至少关联以下 metadata：run list、good-event 数、centrality/vertex pool、平均 mixing depth、electron/photon cuts、energy accessor 和 calibration version、conversion momentum definition、mass/\(p_T\) bin edges、BG normalization factor 及误差、fit model/range/status/covariance、signal-window fraction，以及该点使用的代码 commit。这样才能区分 particle reconstruction、background modeling 和 yield extraction 三类问题。
