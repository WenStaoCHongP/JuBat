> 来源说明：本章源自历史单文件的切分；2026-10-28 按当前源码与审稿问题重编。历史完整单文件未找到，单文件同步未完成。

## CZM 子网格：圈内材料界面内聚力模型

本章区分局部本构、离散求解和损伤反馈。实现说明沿用历史核对身份 `3893fdca543cb116fb7f41a61840a0a955816f69` 加当时会话开始已有的 `src/CzmSolveArcLength.jl` 未提交差异；2026-11-02 只更新理论选择，不重做该历史源码核对。下式除明确星号外均有量纲：开度 m，牵引 Pa，刚度 Pa/m，单位面积能量 J/m²。源码身份、问题裁决和待验证范围见[复核记录](D:/OneDrive/Desktop/lib知识库/lib-knowledge-base/raw/repos/jubat/docs-archive/planning-with-files/理论审稿复核20261028/review_czm_solver.md)。

为避免旧错误公式被新式号冒名替代，本章新式用 `3.R1` 起编号；旧 (3.102)–(3.104) 连通面积定义保留，其余旧 3.* 公式号退役。跨章应按本版章节或新式号引用。

### §3.0a 子网格与拓扑

粗热网格与分层力学网格共享实际角节点 `theta`。每角段有八个分层 Q4，层序为 PE–PCC–PE–SP–NE–NCC–NE–SP。每层使用其材料本构，不是在每个 Q4 内重新施加全叠层 CLT 刚度。

$$N_{seg}=\operatorname{length}(\mathtt{theta})-1,\qquad N_{bulk}=8N_{seg},\qquad N_{coh}=4N_{seg}. \tag{3.R1}$$

PE–PCC、NE–NCC 是两种参数族；双面涂布给出四个真实面，不能把类型数当成面数。Φ 是跨匝拓扑配对，不增加 cohesive 数。`thermal_elem_map` 来自共享角段的父子拓扑；不以重新生成角度、几何最近邻或整匝取整替代。参考网格在全局 XY 装配，曲率由几何携带；径向偏置与严格 Frenet 法向距离的区别见 §1。

### §3.0b 界面识别与节点复制

径向相邻层 1–2、2–3、5–6、6–7 插入 COH2D4；其余组合不插入 CZM。cohesive 两面参考坐标重合、位移自由度独立，连接表必须保留界面两侧身份。是否复制节点及复制归属应按实际拓扑，不能由材料参数族合并两侧节点。无损有限刚度界面仍有柔度；近似完好粘结的无量纲比较应是 $Kh/E\gg1$，不能比较单位不同的 $K$ 与 $E$。

### §3.0c 隔膜界面拓扑

第 3–4、4–5、7–8 层之间提供三个圈内隔膜–电极界面。将跨匝 SP–PE 界面记到外一匝的 PE，则第一圈每角段有三个面段，第二圈起的 Φ 重叠部分每角段有四个。设第一整圈有 $n_\theta$ 个角段、全卷共 $N_{seg}$ 个角段，面段总数为 $3N_{seg}+(N_{seg}-n_\theta)$。该几何计数适用于两种界面模式。

默认 `:merged` 在上述界面使用合并节点。`opt.czm.separator_interface=:frictional` 保留独立的双侧节点，三条圈内界面各有 $N_{seg}+1$ 对，跨匝 Φ 重叠链有 $N_{seg}-n_\theta+1$ 对。配对来自参考网格拓扑，法向由内侧指向外侧，切向沿节点链；每对的线积分权重为相邻有效边长各取一半之和。端部只计实际覆盖的一侧边长。

### §3.0d 隔膜接触与摩擦

以外侧减内侧的相对位移投影得到法向间隙 $g_n$ 和切向相对位移。取压缩压力 $p_n\ge 0$，令 $t_t$ 表示作用在外侧的切向接触牵引。理想单边接触及库仑条件为

$$g_n\ge0,\quad p_n\ge0,\quad p_ng_n=0,\qquad |t_t|\le\mu p_n,\quad t_t=-\mu p_n\operatorname{sgn}(v_{slip})\ \text{（滑移）}. \tag{3.R2}$$

离散求解使用 $p_n=\max(0,\lambda_n-k_n g_n)$。每次全局 Newton 求平衡时冻结法向乘子 $\lambda_n$，增广迭代以求出的 $p_n$ 更新乘子。数值平滑用于预测迭代，接受前按原始单边约束、库仑锥和本构历史重新装配，核对力平衡并按最薄参与层厚的 $10^{-6}$ 检查穿透与受压间隙。取相邻两层厚度为 $h_\ell$，法向使用相应平面假设的弹性系数 $C_{11,\ell}$，切向使用剪切模量 $G_\ell$，刚度取 $k_n=10/\sum_\ell(h_\ell/C_{11,\ell})$、$k_t=10/\sum_\ell(h_\ell/G_\ell)$。因子 10 与间隙容差是算法设定，材料参数来自体单元输入。

切向采用弹性预测及库仑锥返回，张开时切向牵引归零，重闭时按接受点至试探点的线性位移轨迹计入闭合后的切向增量。若从张开进入近零间隙，按端点插值仅计入很小的闭合后切向增量，步内更早重闭引起的滑移需要更细的物理时间步。`load_substep` 细分的是均衡载荷路径。该离散使用固定参考标架，适用于小应变和小滑移。接触虚功及历史独立于箔–涂层内聚本构，见 §6.2.3b。

摩擦模式须显式设置 `friction_mu`。示例用的 $\mu=0.10$ 来自 Shi 等对 Samsung SDI INR21700-50E 卷芯的数值假设，JuBat 的材料界面仍需匹配工况的独立标定。隔膜初皱及塌陷还需要相应几何非线性、约束与缺陷验证。[文献与适用工况](11_附录C_文献引用.md) · [Shi 等（2026）](https://link.springer.com/article/10.1007/s11340-026-01287-1)

### §3.0e 循环与塌陷变量

位移、塑性应变、累积塑性量 $\kappa_p$、真实 GP 损伤和参考节点属于续算历史；几何曲率记为 $\kappa_g$。不圆度指标 $\Delta_{core}$ 需指定测量算子、参考轮廓及单位。循环中 $D$ 不可逆不推出开度或不圆度单调；相同峰值重复循环的率无关峰值型 CZM 不会仅因循环计数自动产生疲劳。`accumulate_cycle_damage!` 的外加增量是附加模型输入，尚不构成自主标定的疲劳定律。

### §3.1 界面运动学与模式比

参考界面切向 $\mathbf t$ 沿递增角度定向，法向 $\mathbf m$ 独立取内侧宿主指向外侧宿主；跳跃 $[\mathbf u]=\mathbf u^+-\mathbf u^-$ 与两侧顺序固定。记 $\delta_t$ 为原文 $\delta_s$ 的切向开度：

$$\boldsymbol\delta=\begin{pmatrix}\mathbf m^T\\\mathbf t^T\end{pmatrix}[\mathbf u],\qquad \delta_n^+=\max(\delta_n,0),\quad\delta_n^-=\min(\delta_n,0),\quad e=\sqrt{(\delta_n^+)^2+\delta_t^2}. \tag{3.R3}$$

压缩不驱动张开损伤；`mix` 中剪切仍可驱动损伤。压缩闭合恢复压缩承载，不清除已有 $D$。等权范数是所选模型定义，不要求纯 I/II 韧度相等。

开度比例 $b=|\delta_t|/e$、固定损伤下的弹性能比例和实际路径分离功比例是不同量。仅在额外刚度及比例加载条件下才可能建立特定对应，不能普遍令 $b^2=G_{II}/(G_I+G_{II})$。

源码 `cohesive_local_frame`、`build_cohesive_geometry` 使用参考网格的固定标架。令位移以 `scale.L` 归一，则本构输入还要换到 `scale.δ_czm`：

$$\widetilde{\boldsymbol\delta}=\Lambda R B_\delta\widetilde u,\qquad\Lambda=\frac{\mathtt{scale.L}}{\mathtt{scale.δ\_czm}}. \tag{3.R4}$$

切线须含同一链式比例。bulk 的 Green–Lagrange 应变不使固定标架 CZM 自动具有有限转动客观性。当前界面限于小转动近似；大转动扩展须随动标架及其导数，验收需对**已有非零开裂**叠加刚体转动。

### §3.2 双线性牵引–分离律及参数

先看单模式有量纲包络。可独立给定 $K,T_{max},G_c>0$，起始与终止开度分别为

$$a=\frac{T_{max}}K,\qquad c=\frac{2G_c}{T_{max}},\qquad c>a\iff K>\frac{T_{max}^2}{2G_c}. \tag{3.R5}$$

$$T(e)=\begin{cases}Ke,&0\le e\le a,\\Ka(c-e)/(c-a),&a<e<c,\\0,&e\ge c.\end{cases}\qquad\int_0^cT(e)\,de=\tfrac12Kac=G_c. \tag{3.R6}$$

$c>a$ 表示软化区间非空；$G_c>0$ 是另一参数要求。起始强度与完整软化耗能分别控制起始和传播，不能把起始储能 $Ka^2/2$ 等同完整韧度。强度与能量可以联合建模，任一局部准则均不自动保证结构求解稳定。

$K$ 可表示真实界面顺应性，或近似粘结的罚刚度，须说明用途及网格/顺应性敏感性。单位换算为 $1\,\mathrm{Pa/m}=10^{-9}\,\mathrm{N/mm^3}$；由 $K=\alpha E/h$ 得到的量级不是电池界面推荐参数。提高罚刚度常使数值更刚，但条件数不满足无条件的 $\operatorname{cond}\propto K$ 定理。

### §3.3 当前损伤模型与历史

#### §3.3.1 `model1` 与 `mix`

当前代码 `bilinear_opening_envelope` 的选项是 `model1` 和 `mix`（旧文“model2”需按此实际名称定位）。`model1` 取 $e=\delta_n^+$，$a=\delta_{n0},c=\delta_{nc}$。`mix` 取式 (3.R3) 的 $e$，并以当前开度方向插值：

$$b=\frac{|\delta_t|}e,\qquad a(b)=\sqrt{\delta_{n0}^2+(\delta_{t0}^2-\delta_{n0}^2)b^\eta},\qquad c(b)=\sqrt{\delta_{nc}^2+(\delta_{tc}^2-\delta_{nc}^2)b^\eta}. \tag{3.R7}$$

零开度直接处于未激活分支，不求未定义比例。给定当前 $a,c$，

$$\widehat D(e,a,c)=\begin{cases}0,&e\le a,\\c(e-a)/[e(c-a)],&a<e<c,\\1,&e\ge c,\end{cases}\qquad D_{n+1}=\max(D_n,\widehat D). \tag{3.R8}$$

这里 $n$ 为已接受物理步下标。变模式时阈值随当前方向变；不能把历史最大开度代入当前阈值重建已丢失损伤。`δ_max_n/t/eff` 为几何峰值诊断，真实 GP 的 $D,D_v$ 才是本构接受史。

$$T_n=K_n\delta_n^-+(1-D_v)K_n\delta_n^+,\qquad T_t=\begin{cases}K_t\delta_t,&\texttt{model1},\\(1-D_v)K_t\delta_t,&\texttt{mix}.\end{cases} \tag{3.R9}$$

因此 $D=D_v=1$ 仅表示退化方向饱和：压缩仍承载，`model1` 的剪切亦仍承载。“完全断裂后所有牵引为零”不适用于该模型。$D$ 是刚度内变量，不是直接测量的裂纹面积或失活体积分数。

#### §3.3.2 曲率与卸载

在固定 $a,c$ 的活动软化段，

$$\frac{dD}{de}=\frac{ca}{e^2(c-a)}>0,\qquad\frac{d^2D}{de^2}=-\frac{2ca}{e^3(c-a)}<0. \tag{3.R10}$$

$D$ 凹增且斜率递减；起始右导数为 $c/[a(c-a)]$，终点左导数为 $a/[c(c-a)]$，均不同于外侧常值分支的零导数。卸载/重载未突破历史门槛时固定 $D$，沿剩余刚度回线；开度可以减小。

#### §3.3.3 BK 与 PPR 的研究边界

式 (3.R7) 是**开度阈值插值，不是能量型 Benzeggagh–Kenane（BK）律**。固定比例、张开–剪切方向 $\delta=e(q_n,q_t)$、$q_n^2+q_t^2=1$ 下，`mix` 的完整功为

$$G_{path}=\tfrac12K_{eff}a(b)c(b),\qquad K_{eff}=K_nq_n^2+K_tq_t^2. \tag{3.R11}$$

该乘积通常不满足 $G_c(\chi)=G_{Ic}+(G_{IIc}-G_{Ic})\chi^{\eta_{BK}}$。若未来采用 BK，必须另定强度起始、能量模式比 $\chi$ 及非比例历史；固定比例路径可按 $c=2G_c/(K_{eff}a)$ 校准终止开度。$\eta_{BK}=1$ 也不普遍等价于线性幂律失效包络。Camanho–Dávila 的[原始报告](https://ntrs.nasa.gov/api/citations/20020053651/downloads/20020053651.pdf)区分起始与传播准则；该复合材料模型不标定电池箔–涂层参数。

旧“P-P”改为 Park–Paulino–Roesler（PPR）。其[原论文](https://doi.org/10.1016/j.jmps.2008.10.003)摘要明确包含断裂能、强度及形状控制；不能说仅三个参数即可自动给出循环卸载律。当前未实现，故不保留未定义替代公式，也不把其势函数解释为本模型已有能力。

### §3.4 自由能、功与耗散

#### §3.4.1 局部热力学分解

本节简记 $\psi=\psi_{coh}$，单位 J/m²，不同于 §0 的单位质量比自由能。固定参数、等温、小转动的 `mix` 模型可取单位参考面积可恢复自由能

$$\psi=\tfrac12K_n(\delta_n^-)^2+\tfrac12(1-D_v)[K_n(\delta_n^+)^2+K_t\delta_t^2]. \tag{3.R12}$$

`model1` 的剪切储能改为 $K_t\delta_t^2/2$，不退化。无黏性 $D_v=D$ 时，

$$Y=-\partial_D\psi=\tfrac12[K_n(\delta_n^+)^2+K_t\delta_t^2],\qquad\mathcal D=\mathbf T\cdot\dot{\boldsymbol\delta}-\dot\psi=Y\dot D\ge0. \tag{3.R13}$$

`model1` 的 $Y$ 仅含张开项。黏性模型的相应功共轭量为 $Y_v=-\partial_{D_v}\psi$，耗散为 $Y_v\dot D_v$；不能把 $D$ 和 $D_v$ 的功重复相加。若参数随温度变化，须加入相应热力学项，以上等温恒参等式不能照搬。

累计外界面机械功 $W(t)=\int\mathbf T\cdot\dot{\boldsymbol\delta}\,dt$ 与累计耗散 $\mathcal A=\int\mathcal D\,dt$ 满足 $W=\psi(t)-\psi(0)+\mathcal A$。裂纹面积导数意义的 $G=-\partial\Pi/\partial A_{crack}$ 是另一对象；即使单位相同，也不能令 $G=W=Y=dW/dD$。累计耗散不以负号加入可恢复自由能；抗力函数须另作本构定义。

#### §3.4.2 单模式包络的精确积分

从无应力未损伤起点单调加载、无黏性、固定 $a,c$，软化区 $a\le e\le c$ 有

$$W(e)=G_c-\frac{Ka(c-e)^2}{2(c-a)},\qquad\psi(e)=\tfrac12K(1-D)e^2,\qquad\mathcal A(e)=G_c\frac{e-a}{c-a}. \tag{3.R14}$$

令 $q(D)=c-D(c-a)$，则

$$e(D)=\frac{ca}{q(D)},\quad W(D)=G_c-\frac{Kac^2(c-a)(1-D)^2}{2q(D)^2},\quad\mathcal A(D)=\frac{Kca^2D}{2q(D)}. \tag{3.R15}$$

损伤起始时 $W=Ka^2/2,\mathcal A=0$；终止时 $\psi=0,W=\mathcal A=G_c$。双线性包络的梯形积分是精确积分，旧 $G(D)$ 端点错误不能归咎“梯形近似”。$D=0$ 覆盖整个弹性区，卸载时 $D$ 固定而 $W,\psi$ 改变，故一般没有只由当前 $D$ 决定 $W$ 的单值映射。循环、变模式及黏性路径需实际积分，不以 $G_cD$ 替代。

### §3.5 局部更新、切线与应力核查

每个界面 GP 独立保存已接受历史 $H_n$。同一物理步所有 Newton/线搜索 trial 从该历史求 $\mathbf T(\delta,H_n)$，收敛及提交态残差复算后一次发布；拒绝候选不能污染历史。合法弧长子步的求解器私有晋级见 §6.10；它不等于 Newton trial 晋级。

物理时间黏性采用后向 Euler：

$$\tau\dot D_v=D-D_v,\qquad\beta_v=\frac{\Delta t_{mech}}{\tau+\Delta t_{mech}},\qquad D_{v,n+1}=D_{v,n}+\beta_v(D_{n+1}-D_{v,n}). \tag{3.R16}$$

$\tau,\Delta t_{mech}$ 都以秒计，后者是两次真实机械更新间累计的接受时间；不能以迭代次数或 $\Delta\lambda$ 替代。当前正 $\tau$ 只允许 `gp_basic`；无黏性/零 $\tau$ 时 $\beta_v=1$。规范历史为 $0\le D_v\le D\le1$；源码只在 $D=1$ 且 $D_v\ge1-10^{-10}$ 时将 $D_v$ 饱和为 1，不是任意夹断许可。

在固定局部标架、张开、活动损伤的光滑分支，令 $K=\operatorname{diag}(K_n,K_t)$：

$$C=(1-D_v)K-(K\boldsymbol\delta)\otimes\nabla_\delta D_v,\quad\nabla D_v=\beta_v(D_e\nabla e+D_a\nabla a+D_c\nabla c), \tag{3.R17}$$

$$D_e=\frac{ca}{e^2(c-a)},\qquad D_a=\frac{c(e-c)}{e(c-a)^2},\qquad D_c=-\frac{a(e-a)}{e(c-a)^2}. \tag{3.R18}$$

历史门槛未突破时梯度为零；历史角点的加载侧选择、压缩法向行及 `model1` 剪切行按实际分支处理。混合切线不保证对称正定。分段交界通常不可微，应明示单侧切线；强行 tanh 平滑可改变起始门槛和耗能。

平衡主链是 $u\to[\mathbf u]\to\delta\to\mathbf T$，并联立 $R_{bulk}+R_{coh}-F=0$；不是先从恢复体应力唯一反演开度。$\delta=T/[K(1-D)]$ 只在给定历史且剩余刚度非零的支路成立，跨软化区不唯一。

体应力投影用于界面平衡诊断；统一取局部 $(s,n)$ 基中的 $\mathbf t=m_n\mathbf e_s-m_s\mathbf e_n$，则

$$T_t=(\sigma_{ss}-\sigma_{nn})m_sm_n+\sigma_{sn}(m_n^2-m_s^2). \tag{3.R19}$$

该定向在 $\mathbf m=\mathbf e_n$ 时给 $\mathbf t=\mathbf e_s$、$T_t=\sigma_{sn}$。若反向切向，必须同步翻转 $T_t,\delta_t$；不可保留原牵引或原开度的符号。有限变形须区分参考/当前面积和 PK/Cauchy 应力，离散恢复应力也不必逐 GP 等于内聚牵引。

### §3.6 损伤反馈：附加闭合与实际接口

#### §3.6.0a 正向状态映射

当前 `compute_czm_strain_inputs` 先对父热 Q4 四节点温度取均值减 $T_0$，再按 `thermal_elem_map` 传到各子体单元；正负极各取父单元**球体积平均**计量比减初值，按 PE/NE 材料分发。被动层只无化学膨胀，仍有自身热膨胀。该路径不是旧文所写已启用的节点稀疏双线性插值；若将来采用另一插值，须独立检查常量保持与误差。

#### §3.6.0b GP 聚合与多面归约

`aggregate_gp_damage_states`以既有固定积分权重形成面上不可逆$D$均值；$D_v$及几何峰值仍各有本构/诊断责任，不从聚合值重建GP历史。旧`map_czm_damage_to_thermal`四面总max/面积因子路径已退役。本期各真实面先平均，再分极取

$$D_{p,e}=\max(D_{P1,e},D_{P2,e}),\qquad D_{n,e}=\max(D_{N1,e},D_{N2,e}).$$

这不是全部GP最大值、四面算术平均、真实裂开面积测量或两极共同LAM。正负极pair可改变而四面globalmax不变，因此电接触缓存不能只比较后者。实际消费状态及时间层见§6.7.2a。

### 3.6.1 损伤依赖的电子接触模型（源码候选已形成、静态审阅完成、未数值验证）

#### 3.6.1a 本期：一热单元一SPMe，分极接触与整厚金属代表路径

固定$\beta_e=\mathrm{areas}_e/\sum\mathrm{areas}$与完整材料/库存，$I_{b,e}=I_{typ}\beta_eq_e$。每套SPMe代表固定材料份额，不复制整电池；共享状态是粗化假设，同温不证明真实两面等流。

初始真实面面积$A_{ki,e}=\ell^*_{ki,e}LH$，$H=\texttt{param\_dim.cell.width}$为电池高度。各极$\rho_k$为面积比接触电阻，按

$$R_{k0,e}=\frac12\left(\frac{\rho_k}{A_{k1,e}}+\frac{\rho_k}{A_{k2,e}}\right),\qquad
R_{c,e}=\frac{R_{p0,e}}{1-D_{p,e}}+\frac{R_{n0,e}}{1-D_{n,e}}$$

构造导通支路接触阻值；不设独立$R_{\rm ref}$。本期金属选整厚$\ell_k=t_k$：

$$R_{{\rm cc},k,e}=\frac12\left(\frac{t_k}{\sigma_kA_{k1,e}}+\frac{t_k}{\sigma_kA_{k2,e}}\right),\qquad R_{{\rm cc},e}=\sum_kR_{{\rm cc},k,e}.$$

金属面积始终为初始值，不随D缩减；接触OFF也保留金属。分极max、双面算术均化与整厚路径均是用户模型选择，不是真实双面网络精确解或全局严格保守界。均匀D并不一般推出$I_b=\beta I$，解析条件见§7.3.2。

$$V_{{\rm term},e}=V_{0,e}-I_{b,e}R_{{\rm cc},e}-I_{b,e}R_{c,e}=V_c,\qquad
P_{c,e}=I_{b,e}^2R_{c,e},\quad P_{{\rm cc},k,e}=I_{b,e}^2R_{{\rm cc},k,e}.$$

$V_0$保留原SPMe体内/动力学/浓差项，`C5`及$\eta_{BV}$不混入外加接触。所有源用同一实际$q_e$与固定β；不改$j_0,a_s,\varepsilon_s$、`cell.area`或锂库存。接触热按完整母热体积、金属热按完整对应金属层体积映射，各自积分恢复功率，详见§4.5.3及§5.2.2/§5.3.2。

任一$D_k=1$先分支定义整粗支路开路：$q=I_b=P_c=P_{cc}=0$，解除该内部SPMe电压的母线等压约束，保留材料/锂和零外通量扩散。全开非零流失败，全开零流母线电压未定义，以mask/NaN表达；不开epsilon漏电、不封顶、不算$0\times\infty$。不可逆D不因压闭恢复，充电反号不是复接；仍导通的异质支路可有零外流均衡电流。

2026-11-03对应HEAD `2d469b3957e8ce3c41dd99ed2059d5cff2040199`加未提交候选，源码候选已形成、静态审阅完成、未数值验证。机械D/D_v本构未由本次文书修改；未来真实GP面积积分、压力恢复和端口网络须各自新模型与证据，不能由这里推出。

#### 3.6.1b 保留的未来细化：真实面电导与双路径

若未来采用 $i_\Gamma=G_{\Gamma0}(1-D)(\phi_s-\phi_{cc})$，必须基于真实面积与已接受 GP 状态积分：$G_{\rm eff}=\int_\Gamma G_{\Gamma0}(1-D)\,dA$。只有两侧各自等势且为相同两个电端点的面才可并联相加；若 $G_{\Gamma0}$ 均匀，才有 $R_\Gamma=\rho_{\Gamma0}/[A_\Gamma(1-\bar D_{A,\Gamma})]$。这与本期分极面均值后max及算术阻值均化不同，不将 max 冒作面积平均。

四面身份为 P1=层1|2、P2=层2|3、N1=层5|6、N2=层6|7。内路径配 P2$(e)$–N1$(e)$，外路径配 N2$(e)$–P1$(e')$ 并跨匝；机械 Φ 配对不能直接当作电子拓扑，同极两面并联还需额外的跨面电子连通。未来可用单 SPMe 状态加两条代数通路，但当两路浓度历史分叉时，共享状态仍是近似。固定电流份额 $I_A=\alpha I_b$、$I_B=(1-\alpha)I_b$ 的功率匹配可定义 $R_E=\alpha^2r_A+(1-\alpha)^2r_B$；等面积等流的四电阻四分之一求和须有真实配对，它不是一般被动并联的精确等效。

压力复接 $G(D,g,p)$ 留待数据与标定：$D$ 不可逆而电子接触可恢复并不表示损伤愈合；历史 $\delta_{max}$ 不能当作即时 gap。上述细化都不作为本期主模型的已实现能力或前置接口要求。

旧截断式 $r_c(D)=r_{c0}/[1-\min(D,D_{max})]$ 被排除的是无依据的电阻上限及其残余导通，并非接触电阻表达本身；不以截断或电导下限让完全断开的通路继续导电。电导式与电阻式只选一种计算同一损失；若面积或电导映射已生成接触电阻，再除同一个 $1-D$ 或放入电流/材料权重会重复计入。

### 3.6.2 历史连通面积解释：与电子接触及材料库存分开

**历史定义与限制**：保留旧面积解释式号 (3.102)–(3.104)，将绝对面积与面积分数拆开；它们不作为新候选的真实面积测量结论：

$$
A_{{\rm conn},e}(D_e)=A_{{\rm conn},0,e}f_e,\qquad f_e=1-D_e. \qquad (3.102)
$$

$$
A_{\rm eff}(D_e)\equiv\frac{A_{{\rm conn},e}}{A_{{\rm conn},0,e}}=f_e=1-D_e\in[0,1]. \qquad (3.103)
$$

$$
\frac{\partial f_e}{\partial D_e}=-1,\qquad
\frac{\partial A_{{\rm conn},e}}{\partial D_e}=-A_{{\rm conn},0,e}. \qquad (3.104)
$$

$A_{\rm eff}$ 只是沿用旧符号的**无量纲连通面积分数**；$A_{{\rm conn},0,e}$ 是 m²，不能通过“令有量纲面积等于 1”混掉单位。$D_e$ 是由 CZM 本构及热网格聚合得到的等效损伤；线性关系 $f_e=1-D_e$ 是模型映射假设，不能从刚度退化变量自动证明实际几何裂开面积恰好相同。多个面取 max 亦不证明正、负极同时隔离相同材料柱。

设 SPMe 所代表材料的投影面积为 $A_{{\rm inv},k,e}$，则颗粒—电解液总反应面积是 $S_{k,e}=a_{s,k}L_kA_{{\rm inv},k,e}$。它与箔—涂层接触面积 $A_{{\rm conn},e}$ 不同；相同支路电流在两种界面上的面电流密度也不同。连通面积减少并不自动使 $a_s$、$j_0$ 或完整材料量减少。

库存解释的完整推导见 §4.5；2026-11-03将固定完整材料主方案细化为分极接触与整厚金属代表路径，B 仅保留对照：

- **已选 A，固定完整材料**：$A_{{\rm inv},k,e}=\beta_e A_0$；接触按§3.6.1a的 $R_{c,e}(D_p,D_n)$ 退化，金属压降独立计入且不随D改变；接触电压直接影响分流。SPMe 用实际电流演化完整材料，逐极满足 $F\dot N_n=-I_b$、$F\dot N_p=+I_b$。只有省略该新增接触本构、仅做电流变量替换时，部分损伤才会从理想并联中消去；这不是所选完整候选。
- **解释 B，活动材料柱**：另加“同一面积柱失去电化学可达性”的假设，$A_{{\rm act},k,e}=f_e\beta_e A_0$，则固定 $f_e$ 时现有路径密度可对应活动库存；动态面积必须把离开区锂转入隔离历史，不能删除材料或用当前浓度回算历史。两极共同 $f_e$ 也是待确认简化。

因此旧文“局部电流密度放大”和“总电流减少”不能不加条件地称为等价：$I_b$、连通面积、代表材料量、BV 面积及边界激励必须同时指定。所选电子接触模型不改变 $j_0,a_s,\varepsilon_s$ 或完整材料面积；$f_c=1-\bar D_A$ 可作为额外的待标定映射，但不能从 CZM 直接认定为实测面积关系。原源码面积权重路径与此模型一般不等价，不能只靠电导/电阻互逆转换，见 §4.5.3。旧商法则电学偏导不能直接搬入新电压闭合。


### 3.6.3 损伤→热阻（候选与停用实现）

一维单位名义面积串联模型应逐面累加：

$$R_{tot}=\sum_\ell\frac{h_\ell}{k_\ell}+\sum_{i=1}^4R_i,\qquad k_{n,eff}=\frac{h_{repeat}}{R_{tot}}. \tag{3.R20}$$

有限 $R_i$、正层导热率给出有限非零 $k_{n,eff}$；只有某热阻发散才可能趋零。四面不同的 $R_i(D_i,g_i,p_i)$ 不能严格用最大 $D$ 替代；串联适用本身还需近一维传热假设。若 $R_i$ 光滑，$\partial k_{n,eff}/\partial D_i=-h_{repeat}R_i'(D_i)/R_{tot}^2$，截断常值区依实际分段求导。

`Materialmatrix.compute_gap_conductance` 是具有接触与间隙并联项的辅助模型，使用 `scale.δ_czm/scale.L` 换算间隙；元素接口读历史最大法向开度，不能冒作当前间隙接触状态。`ThermalDistributed` 的损伤界面热阻装配仍停用，`check_continuous_feedback` 拒绝未实现选项。辅助函数存在不证明完整 $D\to k\to T\to D$ 闭环已接通。界面耗散转热比例也未在本轮标定或接通。

### 3.6.4 本构、实现与验收索引

| 内容 | 当前可追溯位置 | 结论范围 |
|---|---|---|
| 开度阈值、GP trial、切线 | `src/Materialmatrix.jl`：`bilinear_opening_envelope`、`cohesive_response`、`bilinear_damage_gradient` | 当前模型是开度插值；非 BK；D 非面积实测 |
| 标架与整体装配 | `src/czm.jl`：`cohesive_local_frame`、`build_cohesive_geometry`、`assemble_czm_system` | 固定参考标架，小转动界面近似 |
| GP 历史及提交 | `src/CzmSolveCommon.jl`、`src/CzmSolveBasic.jl`、`src/CouplingState.jl` | GP 真实接受史；聚合输出不可逆向恢复 |
| 时间黏性/路径 | `src/CzmSolve.jl`、`src/CzmSolveArcLength.jl` | 物理秒与私有 λ 分开；未提交候选不等于生产验收 |
| 反馈归约 | `src/CallModel.jl`、`src/Materialmatrix.jl` | 旧面积路径已退役；本期面GP均值后分极max控制接触电阻，固定β；源码候选已形成、静态审阅完成、未数值验证 |
| 热反馈 | `src/ThermalDistributed.jl`、`src/Option.jl` | 损伤界面热阻装配停用 |

本轮完成静态理论修正，未运行纯 I/II 完整耗能、变模式历史、卸载重载、物理时间/τ 收敛或有限转动验收。这些试验定义见 §7，不能由公式正确或历史短程 D=0 基线代替。
