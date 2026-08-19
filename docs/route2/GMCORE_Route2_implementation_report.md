# GMCORE Route 2：dry-mass-based 非静力深大气实施报告

> 状态：源码只读审计与设计；本报告不修改 GMCORE 源码。
> 审计基座：`gmcore_upstream` commit `c4fb0ae01e6ab7e4eede3c1254b54097d260e782`。
> 问题样本：`gmcore_deep_control` commit `b50bbd1c5a116bbe3f9ede4a116f6ee63e3d24c5` 加当前未提交修改；因此只把它当作代码草案，不能把该目录的 diff 当作可重放补丁。
> 文献：Wood & Staniforth (2003)，尤其 PDF p.6 的式 (3.2)–(3.5)；Yessad & Wedi (2011)，PDF p.10 的式 (28)–(30)、p.23 的式 (48) 与 p.24–25 的 Appendix C。文献 PDF 和外部参考代码只保留在本地研究资料中，不纳入本仓库。

## 0. 结论与唯一首选架构

采用已经确定的 Route 2，并把它实现为一个**运行时可关闭、浅大气默认完全不变**的分支。唯一首选架构如下。

1. `gz/gz_lev` 始终是物理位势 `Φ`；新增一个纯函数几何模块统一完成 `Φ↔r`、`r→g,C,J,χ`。`χ` 只诊断、不预报、不独立平流。
2. `mgs/mg/dmg` 在深大气分支中改为 `Πm,s/Πm/ΔΠm`；外部 `hyai/hybi` 仍按浅大气定义读入，但初始化后生成内部有效系数 `A_M/B_M`，时间步只使用后者。
3. 新增 `ph_dry/ph_dry_lev=πh`。原 `ph/ph_lev` 继续表示含水质量后的总静力压力；干模式下 `ph=ph_dry`，但绝不再令 `ph=mg`。
4. 垂直非静力求解继续只解 `w`。矩阵中以 `ΔΠm` 代替 `Δπh`、以 `Δχ` 代替 `ΔΦ`、以 `C` 代替压力耦合中的 `g`；求解后先更新真实 `Φ`，再非线性重诊断 `r,g,C,J,χ`。
5. 水平参考球算子本身不改 stencil、拓扑、halo 或极区代码。第一版用固定参考柱得到的随层变化 `r_ref(k)`：标量梯度在调用点乘 `a/r_ref`；连续方程和示踪输送向原散度/平流框架输入 `(a/r_ref)ΔΠm V`；动量矢量不变量项则使用不含 `a/r` 的 `ΔΠm V` 逻辑通量，避免重复缩放。
6. 第一版垂直求解使用每柱局地 `r(i,j,k)`，水平算子只用 `r_ref(k)`，明确忽略地形和扰动位势导致的三维 metric distortion。后续三维 metric 审查不能阻塞 Route 2 的垂直闭合。
7. 常重力和反平方重力共用一个 solver；只在 `Φ↔r`、`g`、`J=C/g` 与初始化转换处分支。禁止把多个局部 deep 开关任意组合。

这个分层使“质量坐标语义变更”和“完整三维球壳 metric”能够独立验收，同时保证 `deep_atmosphere=.false.` 走原语句和原浮点运算顺序。

## 1. 不变量、交错与符号

### 1.1 连续关系

必须由一个模块产生并逐点检查：

\[
\frac{\partial\pi_h}{\partial r}=-\rho_d g,\qquad
\frac{\partial\Pi_m}{\partial r}=-\rho_d C,
\]

\[
C=G(r/a)^2,\quad \chi=\frac{G r^3}{3a^2},\quad
J=\frac{C}{g},
\]

\[
d\Pi_m=Jd\pi_h,\quad d\pi_h=J^{-1}d\Pi_m,
\quad\frac{d\chi}{d\Phi}=J,\quad\frac{d\Phi}{d\chi}=J^{-1}.
\]

源码和问题样本当前都没有显式 `χ`，因而没有一处可判定为“已经正确实现最后两式”。但问题样本在仍把 `dmg` 当 `Δπh` 的同时，把若干 `(a/r)^2` 既乘又除进 solver，形成了等价关系混用；这些系数不能保留。

常重力分支：

\[
g=G,\quad r=a+\Phi/G,\quad J=(r/a)^2.
\]

反平方重力分支：

\[
g=G(a/r)^2,\quad \Phi=Ga(1-a/r),\quad
r=\frac{a}{1-\Phi/(Ga)},\quad J=(r/a)^4.
\]

两分支都必须使用同一 `C=G(r/a)^2` 和 `χ=Gr^3/(3a^2)`。变重力反变换还要硬性检查 `Φ<Ga`、`r>=a+z_min`、所有结果有限。

### 1.2 GMCORE 实际垂直索引

网格把 `full_kds=1`、`half_kds=1`，接口数组长度为 `nlev+1`（[latlon_mesh_mod.F90:158](../../src/meshes/latlon/latlon_mesh_mod.F90#L158)）。当前 `calc_dmg` 使用 `mg_lev(k+1)-mg_lev(k)`，所以：

- `k=1` 是模式顶层；`half k=1` 是顶界，`half k=nlev+1` 是地表；
- `Πm` 向下增大，`r,Φ,χ` 向上增大；
- 正层质量与正几何厚度定义为

\[
\Delta\Pi_{m,k}=\Pi_{m,k+1/2}-\Pi_{m,k-1/2}>0,
\]

\[
\Delta\chi_k=\chi_{k-1/2}-\chi_{k+1/2}>0,
\quad \rho_{d,k}=\Delta\Pi_{m,k}/\Delta\chi_k.
\]

这里报告中的 `k-1/2` 对应 Fortran 接口 `k`，`k+1/2` 对应接口 `k+1`。实现注释必须同时写数学方向和 Fortran 下标，避免把 `Δχ` 写反。

### 1.3 变量与存储位置

| 位置 | 预报/诊断 | Route 2 语义 |
|---|---|---|
| full/cell | 预报 | `u,v,theta_m`; `mg` 只是接口坐标的 full-level 表示 |
| full/cell | 诊断 | `T,p,rhod,DeltaPi_m,DeltaChi,ph_dry,ph` |
| half/interface | 预报 | `w,Phi(gz_lev),Pi_m(mg_lev)` |
| half/interface | 诊断 | `r,chi,g,C,J,p_lev,ph_dry_lev,ph_lev` |
| surface 2-D | 预报 | `mgs=Pi_m,s` |

`latlon_dstate_type` 当前已把 `gz_lev,dmg_lev,mgs,ph_lev` 分开（[latlon_dynamics_types_mod.F90:31](../../src/dynamics/latlon/latlon_dynamics_types_mod.F90#L31)），适合扩展，但注册说明仍称 `dmg` 为 dry-air weight，必须随深分支 metadata 改成 deep dry-mass coordinate increment。

## 2. 模块边界与调用顺序

### 2.1 新模块

新增 `src/dynamics/deep_atmosphere_metrics_mod.F90`，它是所有几何公式的唯一所有者，提供纯 elemental 过程：

```fortran
phi_from_r(r, variable_gravity)
r_from_phi(phi, variable_gravity)
metrics_from_r(r, grav, cap_c, jac, chi)
metrics_from_phi(phi, r, grav, cap_c, jac, chi)
```

`const_mod` 只保留 `G=g(a)`、`a=radius` 等行星常数（当前定义见 [const_mod.F90:46](../../src/utils/const_mod.F90#L46) 与 Earth 赋值 [const_mod.F90:100](../../src/utils/const_mod.F90#L100)）。不要把时变/三维几何放入全局常数模块。

新增 `src/dynamics/vert_coord/deep_mass_coord_mod.F90`，负责：

- 浅坐标有效 `A_F/B_F` 的提取；
- `A_M/B_M` 生成、广播、检查和 metadata；
- `Pi_m(eta)=A_M+B_M Pi_m,s` 及其 tendency；
- 旧初值 `πh↔Πm` 转换。

`vert_coord_mod` 仍通过过程指针派发（当前接口 [vert_coord_mod.F90:35](../../src/dynamics/vert_coord/vert_coord_mod.F90#L35)，绑定 [vert_coord_mod.F90:109](../../src/dynamics/vert_coord/vert_coord_mod.F90#L109)），不在每个消费者里判断 coordinate 类型。

### 2.2 开关

在 `gmcore_control` 添加：

```fortran
logical :: deep_atmosphere = .false.
logical :: deep_variable_gravity = .false.
```

原位置见 [namelist_mod.F90:59](../../src/utils/namelist_mod.F90#L59)、namelist [namelist_mod.F90:214](../../src/utils/namelist_mod.F90#L214)。初始化时强制：

- `deep_atmosphere` 首版只允许 `baroclinic .and. nonhydrostatic`；
- `deep_variable_gravity` 只有在 `deep_atmosphere` 时有效；
- 不提供 `use_mesh_change/use_hor_nct/use_vert_nct` 这种可产生不闭合方程组的用户组合；
- 两开关和 coordinate schema version 写入输出/restart 属性，位置可沿用 [namelist_mod.F90:582](../../src/utils/namelist_mod.F90#L582)。

### 2.3 正式时间步顺序

深分支每个动力步固定为：

1. `mgs→mg_lev→dmg`，全部是 `Πm`；
2. 从当前 `Φ` 诊断旧时刻 metrics；
3. 计算含 metric 的 dry-mass 水平通量、`dmgsdt` 与 `dotPi_m=mfz_lev`；
4. 原 `nh_adv_scheme` 同时平流 `w` 和 `Φ`；
5. 构造 `w†,Φ†`，由 `Φ†` 诊断冻结的 `r†,g†,C†,J†,χ†`；
6. 只解 `w(n+1)`，再更新 `Φ(n+1)`；
7. 从最终 `Φ` 精确重诊断 metrics、`Δχ,rhod,p,p_lev`；
8. 诊断 `πh=ph_dry`，再叠加湿质量得到 `ph`；
9. 更新所有 full/edge metric view 后进入后向 PGF。

当前后向顺序是先 `nh_solve`、再 `operators_prepare` 和 PGF（[latlon_gmcore_mod.F90:577](../../src/dynamics/latlon/latlon_gmcore_mod.F90#L577)），可保留，但 `nh_solve` 内部必须自行完成第 5–8 步，不能等待后面的 `operators_prepare`。

## 3. `A_F/B_F → A_M/B_M` 与旧初值转换

### 3.1 先还原 GMCORE 的有效浅系数

当前 hybrid 公式是（[hybrid_coord_mod.F90:143](../../src/dynamics/vert_coord/hybrid_coord_mod.F90#L143)）：

\[
\pi_k=h_{A,k}(p_0-p_t)+h_{B,k}(\pi_s-p_t)+p_t.
\]

因此传给 Yessad Appendix C 的 Pa 制有效系数必须是：

\[
A_{F,k}=h_{A,k}(p_0-p_t)+(1-h_{B,k})p_t,\qquad B_{F,k}=h_{B,k},
\]

而不是直接把 dimensionless `hyai` 当 Pa。参考接口压力为

\[
\pi_{r,k}=A_{F,k}+B_{F,k}\pi_{s,r},\qquad \pi_{s,r}=101325\ {\rm Pa}
\]

（允许 namelist 覆盖，但必须写入 restart）。

### 3.2 有初始 `Φ` 时的首选路径

这是 GMCORE 的默认首选，不迭代。

1. 读取/构造旧接口 `πh_k` 与物理 `Φ_k`。若输入是 geometric height，先通过所选重力律转为 `Φ`，不能做 `gz=Gz`。
2. `Φ_k→r_k→g_k,C_k,J_k,χ_k`。
3. 顶界锚定 `Πm,1=πh,1`；由顶向地表积分：

\[
\Delta\Pi_{m,k}=\bar J_k(\pi_{h,k+1}-\pi_{h,k}),\qquad
\bar J_k=\tfrac12(J_k+J_{k+1}).
\]

第一版采用梯形规则；以后可增加 Gauss quadrature，但正向和回代必须共享同一个 layer operator。
4. `Πm,k+1=Πm,k+ΔΠm,k`，底值即 `Πm,s`。每个实际初值柱这样转换。
5. `A_M/B_M` 只能是一组全局系数：用按参考球面积加权、按 `πr` 对齐后的确定性参考柱（root 计算、广播）重复上述转换，得到 `tildeΠr,k` 与 `tildeΠs,r`。
6. 按 Yessad Appendix C：

\[
A_{M,k}=\frac{\widetilde\Pi_{r,k}}{\pi_{r,k}}A_{F,k},\qquad
B_{M,k}=\frac{\widetilde\Pi_{r,k}}{\pi_{r,k}}
         \frac{\pi_{s,r}}{\widetilde\Pi_{s,r}}B_{F,k}.
\]

模式内此后只用 `Πm,k=A_M,k+B_M,k Πm,s`。`A_F/B_F` 仅保留为输入 provenance。

逐柱积分得到的是旧层面的目标坐标 `Πm,target,k`；它一般不会与单一全局 `A_M+B_M Πm,s` 在每个接口完全重合。旧初值转换因此必须再做一次明确的 vertical remap：

1. 取 `Πm,s=Πm,target,bottom`，由全局 `A_M/B_M` 生成模式实际接口 `Πm,model,k`；
2. 把旧接口 `Φ(Πm,target)` 单调插值到 `Πm,model`，不得插值 `χ`；
3. 对 `ΔΠm theta_m` 和各 `ΔΠm q` 做 layer-overlap conservative remap，再除新 `ΔΠm`；u/v 用与现有初始化一致的高阶单调 remap；
4. 若旧非静力文件含 `p-πh`，转换前保存该 departure，按同一 full-level mapping 插值后恢复 `p=πh+(p-πh)_remap`；不引入预报变量 `Q`；
5. 最后由 remapped `Φ` 精确重诊断 metrics、`ph_dry` 与 EOS state。

不能把逐柱所有 `Πm,target,k` 写入 `mg_lev` 后又在第一步时间推进用全局 A/B 覆盖；那会制造一次无记录的初始冲击。

### 3.3 `Φ` 不可用时的 Yessad Appendix C 迭代

只允许初始化、旧文件转换或 A/B 生成调用：

1. 保存原 `πh,s`、各接口 `πh` 和 `p-πh`；地表半径由地形给定。
2. 第 0 猜测：在 Yessad 式 (30) 中暂以 `πh` 代替 `Πm`，从地表向模式顶积分

\[
r_k^3=r_s^3+\frac{3a^2}{G}
\sum_{l=k}^{N}\left(\frac{R_dT}{p}\right)_l\Delta\Pi_l.
\]

初次令 `ΔΠ_l=Δπh_l`。求和方向必须是 `k=N...1`。
3. 由 `r^(q)` 得 `J^(q)`，从顶向底用式 (28) 的离散形式 `ΔΠ=Jbar Δπh` 得 `Π_ref^(q)` 和新 `Πs^(q+1)`。
4. 用 Appendix C 比例更新 `A_M/B_M`；以 `Π_k=A_M,k+B_M,k Πs^(q+1)` 重建接口，再用式 (30) 从地表向顶更新 `r^(q+1)`。
5. 重复 3–4。默认 `max_iter=50`，同时满足

```text
abs(Pis(q+1)-Pis(q)) <= max(1e-6 Pa, 1e-12*abs(Pis))
max_k abs(r(q+1)-r(q)) <= max(1e-6 m, 1e-12*max_k r)
```

才算收敛；NaN、非单调或超迭代次数都应 fail-fast，不能静默退回浅坐标。

式 (30) 的 `R_dT/p` 必须对应 `1/rho_d`；含湿初始化时从当前 EOS 明确诊断 `rho_d`，不能把总密度混入 dry coordinate。

### 3.4 可逆性与单调性验收

用生成时保存的同一 `Jbar_k` 回代：

\[
\Delta\pi_{h,k}=\Delta\Pi_{m,k}/\bar J_k.
\]

验收：

- `max |πh_roundtrip-πh| <= 1e-6 Pa` 且相对误差 `<=1e-12`；
- 所有 `Δπh>0, ΔΠm>0, Δχ>0, rhod>0`；
- `A_M+B_M Πs` 对允许的 `[Πs,min,Πs,max]` 全区间均严格向下递增；
- 顶界 `Πtop=πtop`，底界等于预报 `mgs`；
- MPI 分解改变时 `A_M/B_M` 位级一致。

上述 `1e-6 Pa/1e-12` 是**同一层面坐标变换**的 round-trip 门槛。旧初值 remap 另行验收：column-integrated dry mass、`ΔΠ theta_m` 和 tracer mass 到并行归约误差；接口 `Φ` 与非守恒风场采用所选插值阶的收敛门槛，不能要求它们达到坐标变换的机器精度。

### 3.5 量级

GMCORE Earth 半径 `a=6.37122e6 m`。100 km 顶处：

| 分支 | `r/a` | `J_top` | 相对 1 的差 |
|---|---:|---:|---:|
| 常重力 | 1.01569558 | 1.03163751 | 3.164% |
| 反平方重力 | 1.01569558 | 1.06427596 | 6.428% |

这只是顶层 Jacobian，**不是** `Πm,s` 增幅；绝大部分空气在低层。Yessad 对约 80 km 的实际天气/气候柱给出地面 `Πm,s-πh,s` 约 `O(200 Pa)`，Earth/100 km 也应预期 `O(10^2–10^3 Pa)` 而非 3–6 kPa，精确值必须由参考柱积分得到。Yessad Appendix C 的 `a=100 km` 放大表则给出底部 `πs=100000 Pa`、`Πm,s=166217 Pa`，并出现例如 `A_F/B_F=(11543,.58932)` 到 `A_M/B_M=(21939,.67384)` 的巨大变化；该表适合作为 reduced-radius 回归，不能当 Earth 系数。

## 4. 几何诊断与 `ph_dry`

### 4.1 诊断 kernel

每次从 `Φ` 诊断时按以下固定顺序：

```text
Phi -> r -> g and C -> J=C/g -> chi
```

随后在 full layer 构造 `Δχ=χ(k)-χ(k+1)` 和 `rhod=ΔΠm/Δχ`。`r,g,C,J,χ` 都从同一个 `r` 计算，不能分别插值出彼此不一致的值。full-level metrics 应先从 full-level `Φ` 直接计算；只有 u/v edge view 才从 full metric 以现有对称平均生成。垂直 solver 使用接口 metrics。

`calc_rhod` 当前是 `dmg/(gz_lev(k)-gz_lev(k+1))`（[latlon_space_operators_mod.F90:344](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L344)），Route 2 只允许改成 `dmg/dchi`；不能先算 `ΔΦ` 后乘一个随意的 `J`。

### 4.2 从 `Πm` 诊断 dry hydrostatic pressure

顶界取物理 `πh,top=ptop`，由顶向底：

\[
\pi_{h,k+1}=\pi_{h,k}+\overline{J^{-1}}_k\Delta\Pi_{m,k},
\qquad \overline{J^{-1}}_k\approx\frac12(J_k^{-1}+J_{k+1}^{-1}).
\]

该层 quadrature 与初始化转换共享实现。full pressure 沿用现有对称 full/half 映射以避免无关离散改变。

含湿量时，若 `qm` 是总水质量/干空气质量，层总静力压力增量为

\[
\Delta ph_k=(1+q_{m,k})\Delta\pi_{h,dry,k}.
\]

所以当前 [calc_ph:188–228](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L188) 中直接累加 `dmg*(1+qm)` 必须拆成：先诊断 `ph_dry_lev`，再累加 `(1+qm)*dph_dry`。干模式 `ph=ph_dry`；两者均与 `mg=Πm` 不同。

### 4.3 `calc_gz` 的角色

当前 `calc_gz` 用 hypsometric 关系由压力向上积分 `gz`（[latlon_space_operators_mod.F90:578](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L578)）。因为 `dΦ=-R_dT_v d ln πh` 对变重力仍成立，它可用于**静力初始化重建**，输入改为 `ph_dry`/物理 `ph` 后公式无需乘 radial factor；时间步中 `Φ` 仍由 NH 方程预报，不能再次调用 `calc_gz` 覆盖。

## 5. 非静力 `w–Φ–p` solver 的离散实现

### 5.1 保留的现有骨架

`nh_solve` 已依次平流 `w` 和 `gz`（[latlon_nh_mod.F90:48](../../src/dynamics/latlon/latlon_nh_mod.F90#L48)）；`calc_adv_lev` 是质量通量形式（[latlon_nh_mod.F90:112](../../src/dynamics/latlon/latlon_nh_mod.F90#L112)）；Thomas 解只覆盖内部接口（[latlon_nh_mod.F90:184](../../src/dynamics/latlon/latlon_nh_mod.F90#L184)）。这些结构保留。

当前 solver 的关键浅假设是：

- `Φ†=Φn+advΦ+g dt(1-beta)w*`（[latlon_nh_mod.F90:232](../../src/dynamics/latlon/latlon_nh_mod.F90#L232)）；
- 竖直压力项用 `g Δp/Δmg`；
- EOS 用 `Δmg` 和 `ΔΦ`；
- 最终 pressure half level 实际通过插值构造，而非顶向下动量重建（[latlon_nh_mod.F90:332](../../src/dynamics/latlon/latlon_nh_mod.F90#L332)）。

最后一点必须纠正：本基座当前实现与“GMCORE 当前方法”的文字预期不一致；Route 2 应恢复顶向下的垂直动量重建，不保留该插值。

### 5.2 predictor 与冻结量

令 `L=rho_d/rho=1/(1+qm)`；代码中当前除以 `(1+qm)` 说明就是这个约定，必须用 dry test `L=1` 和 moist column test 再确认。

第一版在一次 solve 内冻结 `g†,C†,J†,L†`：

\[
\Phi_l^\dagger=\Phi_l^n+\Delta t\,adv_\Phi^*
 +(1-\beta)\Delta t\,g_l^*w_l^*,
\]

\[
r^\dagger,g^\dagger,C^\dagger,J^\dagger,\chi^\dagger
 \leftarrow \Phi^\dagger.
\]

显式 vertical predictor：

\[
w_l^\dagger=w_l^n+\Delta t
\left[adv_w^*+\frac{u_l^2+v_l^2}{r_l}
+2\Omega u_l\cos\varphi-g_l+F_l\right]
+ (1-\beta)\Delta t L_l C_l
\frac{p_l^*-p_{l-1}^*}{\Delta\Pi_{m,l}^{full-full}}.
\]

这里 `F` 不含 gravity、pressure、curvature 和 NCT，避免重复计入。符号与问题样本的垂直项 [nh_mod.F90:359](https://github.com/ligeer76/gmcore_deep_control) 一致，但系数必须重写。

### 5.3 EOS 线性化

沿用当前 pressure-update 形式，只做 Route 2 变量替换：

\[
p_k^\dagger=p_k^n+\gamma p_k^n\left[
\frac{(\Delta\Pi_m\theta_m)_k^{n+1}}
     {(\Delta\Pi_m\theta_m)_k^n}
-\frac{\Delta\chi_k^\dagger}{\Delta\chi_k^n}
\right].
\]

矩阵中的唯一线性几何关系是

\[
\chi_l^{n+1}\simeq\chi_l^\dagger+
\beta\Delta t C_l^\dagger w_l^{n+1},
\]

所以

\[
p_k^{n+1}=p_k^\dagger-H_k
(C_k w_k-C_{k+1}w_{k+1}),\qquad
H_k=\frac{\gamma p_k^n\beta\Delta t}{\Delta\chi_k^n}.
\]

这不是完整 `χ` 时间方程，最终 `χ` 不得使用这个线性值。

### 5.4 可直接编码的三对角系数

对内部接口 `l=2...N`，令上层 full cell 为 `l-1`、下层为 `l`，并定义

\[
S_l=\frac{\beta\Delta t L_l C_l}
          {\Delta\Pi_{m,l}^{full-full}}.
\]

把隐式 pressure correction 移到左端，可用归一化矩阵：

\[
A_l=-S_l H_{l-1}C_{l-1},
\]

\[
B_l=1+S_lC_l(H_{l-1}+H_l),
\]

\[
D_l=-S_lH_lC_{l+1},
\]

\[
R_l=w_l^\dagger+S_l(p_l^\dagger-p_{l-1}^\dagger).
\]

实现可整体乘 `ΔΠm_full-full` 以延续当前 mass-scaled Thomas 形式，但单元测试必须同时对比归一化矩阵。边界已知 `w_top=0` 和 `w_bottom` 的贡献移入 RHS；首尾 off-diagonal 置零。所有 `A,D<=0`、`B>0`，并检查对角占优；失败输出 `i,j,k,ΔΠ,Δχ,C,L,p` 后终止。

### 5.5 边界、最终更新与 pressure

- 顶界：固定 material lid，`w_top=0`、`dotΠm_top=0`；顶界 `Φ` 的 advective tendency 必须与之相容。
- 地表：当前 `w_s=-advΦ_s/G`（[latlon_nh_mod.F90:164](../../src/dynamics/latlon/latlon_nh_mod.F90#L164)）改为 `w_s=-advΦ_s/g_s`；静止地形通常给零。`dotΠm_s=0`。
- 解后先做

\[
\Phi_l^{n+1}=\Phi_l^\dagger+\beta\Delta t g_l^\dagger w_l^{n+1},
\]

再精确执行 `Φ→r→g,C,J,χ`，用最终 `Δχ` 诊断 `p(n+1)`：

\[
p_k^{n+1}=p_k^n+\gamma p_k^n\left[
\frac{(\Delta\Pi_m\theta_m)_k^{n+1}}
     {(\Delta\Pi_m\theta_m)_k^n}
-\frac{\Delta\chi_k^{n+1}}{\Delta\chi_k^n}
\right].
\]

half pressure 从模式顶 `p_lev(1)=ptop` 向下，用垂直动量反解的 `∂p/∂Πm` 对相邻两个接口作梯形积分：

\[
R_l^{vert}=\frac{1}{L_lC_l}\left[
\frac{w_l^{n+1}-w_l^n}{\Delta t}-adv_{w,l}-curv_l-ntc_l+g_l-F_l
\right],
\]

\[
p_{lev,k+1}=p_{lev,k}
+\frac{\Delta\Pi_{m,k}}{2}(R_k^{vert}+R_{k+1}^{vert}).
\]

问题样本 [nh_mod.F90:587](https://github.com/ligeer76/gmcore_deep_control) 的“顶向下”循环骨架可借用；其中 `factor_r/g`、`dmg=Δπ` 的公式必须废弃并替换成上式。检查 reconstructed half pressure 正值、单调，并用它重算 full pressure时与 EOS full pressure的差异作为 solver residual 输出，而不是覆盖 EOS 结果。

Rayleigh damping 当前用 `gz/g` 判高度（[latlon_nh_mod.F90:311](../../src/dynamics/latlon/latlon_nh_mod.F90#L311)）；深分支必须用 `z=r_from_phi(Φ)-a`。第一版不做内部非线性迭代；若声波测试显示冻结 metric 误差主导，再加恰好一次 Picard：以第一次最终 metrics 重装矩阵重解，不改变预报状态。

## 6. 连续方程、坐标速度与通量

### 6.1 为什么连续通量必须含 `a/r`

由 `dΠm=-rho_d G(r/a)^2dr`，每个参考球面积单元的真实干质量是

\[
dM_d=\frac{dA_a}{G}\,d\Pi_m.
\]

因此总干质量恰为 `sum(area_cell*ΔΠm)/G`，不再乘 `(r/a)^2` 或除局地 `g`。通过经纬向侧面的层积分质量通量映射到半径 `a` 的原散度时为

\[
F_x^{mass}=\frac{a}{r}\Delta\Pi_m u,\qquad
F_y^{mass}=\frac{a}{r}\Delta\Pi_m v.
\]

所以保持 [div_operator](../../src/meshes/latlon/latlon_operators_mod.F90#L257) 不变，在 `calc_mf` 当前 `dmg*u` 位置（[latlon_space_operators_mod.F90:692](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L692)）输入 `u_metric=(a/r_ref)u`。`calc_grad_mf` 与 `calc_dmgsdt`（[latlon_space_operators_mod.F90:1145](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1145)、[1207](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1207)）的求和结构不变。

### 6.2 两种逻辑通量，不能混用

当前同一 `mfx/mfy` 同时被连续/示踪和 `calc_coriolis` 消费（后者见 [latlon_space_operators_mod.F90:1032](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1032)）。Route 2 必须明确：

```text
continuity/tracer flux : F_mass = (a/r) DeltaPi_m V
momentum PV flux       : F_mom  = DeltaPi_m V = (r/a) F_mass
```

首选实现只存 `F_mass`，在 momentum wrapper 生成 scratch `F_mom`。若把 `F_mass` 直接送进现有 PV flux，Coriolis/vorticity acceleration 会错误地多乘一个 `a/r`。

### 6.3 `dotΠm` 与 `omg`

`calc_mfz` 当前通过 hybrid `B` 的 surface tendency 和累计水平质量散度构造接口 flux（[latlon_space_operators_mod.F90:372](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L372)）。Route 2 保留算法，但过程指针必须返回 `B_M`，输出语义改为 `dotΠm`：

\[
\dot\Pi_{m,k+1/2}=-B_{M,k+1/2}\partial_t\Pi_{m,s}
-\sum_{l=1}^{k}\nabla_a\cdot F_l^{mass}.
\]

显式把顶、底接口设为 0；底部累计残差必须接近机器精度。当前 `calc_omg`（[latlon_space_operators_mod.F90:230](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L230)）不能再把 coordinate flux 当 physical pressure velocity。首选是：

- aux 新名 `pidot_lev` 保存 `dotΠm`；
- `omg=dπh/dt` 单独从 `πh` tendency/时间差和一致 transport 诊断，供 physics；
- 过渡期即使底层字段仍叫 `mfz_lev`，metadata 也必须写 `deep dry-mass coordinate velocity (Pa s-1)`。

### 6.4 FFSL/SWIFT 与 Courant

物理局地水平长度是 `(r/a)*mesh%de_lon/lat`，故

\[
CFL_x=\frac{a}{r}\frac{u\Delta t}{de\_lon_a},\qquad
CFL_y=\frac{a}{r}\frac{v\Delta t}{de\_lat_a}.
\]

当前 CFL 直接用 `u*dt/de_lon`（[latlon_adv_batch_mod.F90:667](../../src/dynamics/latlon/adv/latlon_adv_batch_mod.F90#L667)），首选做法是给 advection batch 传 `u_metric,v_metric`，而不是修改每个 upwind/FFSL kernel。这样整数跨格和 fractional flux 都共享同一 metric。FFSL 内部又用 `mesh%de_lon/de_lat` 累计跨格质量（[latlon_ffsl_mod.F90:390](../../src/dynamics/latlon/adv/latlon_ffsl_mod.F90#L390)），所以不能只改 CFL 而不改传入 mass flux。

## 7. 水平动量、局地长度与 PGF

### 7.1 第一版 radial metric 约定

垂直 solver 使用每柱 `r(i,j,k)`；水平 operator metric 使用初始化参考柱固定的 `r_ref_full(k)`、`r_ref_half(k)`。u/v edge 的 `a/r_ref` 只随 k 变，因此不会破坏现有 halo 和极区 Stokes 求和。该近似忽略：

- 地形导致的同一 eta 面半径起伏；
- 非静力 `Φ` 扰动导致的水平 metric 扰动；
- terrain-following cross metric。

后续三维 metric 版本必须重新验证 mimetic/能量性质，不能把 `r(i,j,k)` 简单逐点塞进现有参考球 stencil。

### 7.2 逐算子系数

| 运算 | 原参考球算子 | 第一版 Route 2 调用方式 | 不能做的事 |
|---|---|---|---|
| 标量梯度 | `grad_a(q)` | `(a/r_ref_edge) grad_a(q)` | 不能修改 `de_lon/de_lat` 全局数组 |
| dry-mass 散度 | `div_a(F)` | 输入 `F=(a/r_ref)ΔΠm V`，输出不再乘因子 | 不能输入已缩放通量后再乘 `a/r` |
| tracer transport | 原 mass-flux scheme | trajectory 用 `(a/r_ref)V`，flux 用 `F_mass` | 不能只改 CFL |
| radial vorticity | `curl_a(u,v)` | `zeta_r=(a/r_ref_vtx)curl_a(u,v)` | 三维 r 时不可直接逐点外乘而不审 cross terms |
| KE gradient | 当前差分 | 在 [calc_grad_ke](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1101) 的结果乘 `a/r_ref_edge` | 不能把整个 momentum RHS 统一缩放 |
| PV | `(zeta+f)/ΔΠm` | denominator 改语义即可；`zeta` 用上式、`f=2Ωsinφ` | 不能给 `f` 乘 `a/r` |
| vector-invariant momentum | `F*PV` | 使用 `F_mom=ΔΠm V` | 不能使用含 `a/r` 的连续通量 |
| Laplacian/filter | 参考球长度 | 每种算子按阶数审计；二阶 Laplacian leading factor `(a/r)^2` | 不能全局文本替换 |

参考球物理长度与面积在 mesh 初始化时固定使用 `radius`（[latlon_mesh_mod.F90:223](../../src/meshes/latlon/latlon_mesh_mod.F90#L223)），所以调用点缩放是保持现有 mesh/operator 的正确位置。

### 7.3 曲率与完整 Coriolis

现有浅大气 vector-invariant 水平项保留；新增单独可输出的 deep tendencies：

\[
T_u^{deep}=-\left(\frac{u}{r}+2\Omega\cos\varphi\right)w,
\qquad T_v^{deep}=-\frac{v}{r}w,
\]

\[
T_w^{deep}=\frac{u^2+v^2}{r}+2\Omega u\cos\varphi.
\]

这些符号与问题样本水平实现 [operators_mod.F90:1191](https://github.com/ligeer76/gmcore_deep_control) 及垂直实现 [nh_mod.F90:359](https://github.com/ligeer76/gmcore_deep_control) 一致。可以复用插值位置和 tendency 分组的思路，但首选实现应：

- 从 final/appropriate stage 的 `w,r,u,v` 以与动能一致的对称插值构造 edge/interface 值；
- 把 `uw/r` 与 NCT 分项分别输出，便于预算；
- 检查水平–垂直曲率交换对总动能只作内部转换；
- 在极点沿用现有布局，不用 `tan(phi)` 新公式。

### 7.4 水平 PGF 的唯一 continuum target

Wood 的 deep mass-coordinate 水平 pressure force（干方程）在 GMCORE 的参考球梯度记号下应离散逼近：

\[
\mathcal P_h=-\left[
\alpha_d\frac{a}{r}\nabla_a p
+\frac{r}{a}\left(\frac{\partial p}{\partial\Pi_m}\right)_\eta
\nabla_a(Gr)
\right],
\]

湿模式再按已经核对的 `L=rho_d/rho` 约定一致推广。第二项等价地来自 Wood 的 `(r/a)^2 (∂p/∂Πm) ∇_r(Gr)`。

因此 PGF kernel 接口必须显式接收 `p,Πm,r,Gr,Φ,J(or invJ),L`：

- `a/r` 只负责壳层水平 metric；
- `J` 负责 `πh↔Πm` 和离散 hydrostatic cancellation，不可替代 `(r/a)^2=C/G`；
- `Gr` 是坐标变换项；
- `Φ` 是预报物理位势，用于几何和静力平衡；反平方重力时 `∇Φ != ∇(Gr)`。

当前 `lin97` 把 `Δgz` 与 Exner 差组合在斜层面 stencil 中（[latlon_pgf_lin97_mod.F90:23](../../src/dynamics/latlon/pgf/latlon_pgf_lin97_mod.F90#L23)），`ptb` 又把 `mg/dmg` 当物理参考压力（[latlon_pgf_ptb_mod.F90:61](../../src/dynamics/latlon/pgf/latlon_pgf_ptb_mod.F90#L61)）。首选不是给现有结果外乘 `a/r`，而是新增 `latlon_pgf_deep_mass_mod.F90`：沿用 lin97 的 C-grid 取点和 cancellation 配对，但用上式重新推导每一对 pressure/`Gr` 差；完成平地、地形静止测试后才允许 deep 分支使用。`pgf_ptb` 的 reference state 则分别保存 `Πm_ref,πh_ref,χ_ref,Φ_ref`，不能继续一数组多义。

## 8. 过程级源码映射

下表中的“分支”均指 `deep_atmosphere` 内；浅分支保持原路径和运算次序。

### 8.1 垂直坐标、状态和诊断

| 文件/过程 | 当前语义 | Route 2/替换系数 | 常/变重力 | 上游 → 下游 | 主要风险 | 验证 |
|---|---|---|---|---|---|---|
| [vert_coord_mod.F90:76](../../src/dynamics/vert_coord/vert_coord_mod.F90#L76) `vert_coord_init` | 直接绑定 shallow sigma/hybrid/smooth | 深 hybrid 绑定 `A_M/B_M` provider；外部 A/B 仅输入 | A/B 生成时 J 分支 | namelist,A_F/B_F,ref column → `calc_mg`,mesh levels | init 顺序早于 IC Φ | 拆成 raw init + post-IC finalize；MPI 位级检查 |
| [hybrid_coord_mod.F90:143](../../src/dynamics/vert_coord/hybrid_coord_mod.F90#L143) `calc_mg` | 返回 hydrostatic pressure coordinate | 返回 `Πm=A_M+B_M Πm,s`；`A_F/B_F` 不再直用 | 无 timestep 分支 | A_M/B_M,mgs → mg | ptop offset 转换错误 | reference/profile exact test |
| [latlon_space_operators_mod.F90:151](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L151) `calc_mg` | `mg=πdry` | `mg=Πm` | 无 | A_M/B_M,mgs → dmg,phdry,mfz | full-level 平均语义 | interface monotonic、top/bottom anchor |
| [latlon_space_operators_mod.F90:613](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L613) `calc_dmg` | `Δπdry` | `ΔΠm`; 计算方式不变 | 无 | mg → mass flux,EOS,physics conservative vars | halo/极点和负质量 | positive mass,global sum |
| [latlon_space_operators_mod.F90:188](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L188) `calc_ph` | dry 时 `ph=mg`；湿时 `Δph=(1+qm)Δmg` | 先 `Δπdry=invJbar ΔΠm`，再 `Δph=(1+qm)Δπdry` | `invJ=(a/r)^2` 或 `(a/r)^4` | final J,dmg,qm → thermodynamics,physics,PGF | ph/mg 再次混用 | dry round-trip、moist column weight |
| 新 `calc_deep_metrics` | 无 | `Φ→r,g,C,J,χ,Δχ` | 公式模块分支 | gz → solver,rhod,phdry,PGF | Φ/χ/Gr 混用 | analytic unit tests、finite-difference derivatives |
| [latlon_space_operators_mod.F90:344](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L344) `calc_rhod` | `Δmg/ΔΦ` | `ΔΠm/Δχ` | 只由 χ 体现 | dmg,chi_lev → EOS,physics | Δχ 符号 | uniform shell analytic density |
| [latlon_space_operators_mod.F90:578](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L578) `calc_gz` | 从 ph/T 静力积分 Φ | 仅初始化；输入真实 hydrostatic pressure，公式不乘 metric | Φ→r 后再分支 | phdry/T,gzs → initial Φ | timestep 覆盖预报 Φ | hypsometric column |
| [latlon_space_operators_mod.F90:230](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L230) `calc_omg` | hydrostatic pressure velocity诊断 | 拆出 `pidot=dotΠm`；另诊断 physical `omg=dπh/dt` | J 和 metric tendency | mass flux,J,Φ → physics | 把 dotΠ 传给 CAM | finite-difference πh budget |
| [latlon_space_operators_mod.F90:372](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L372) `calc_mfz` | shallow coordinate vertical mass flux | 同结构、B 改 `B_M`、语义 `dotΠm` | 无 | div Fmass,dmgsdt,B_M → vertical advection | 边界未显式归零 | top/bottom zero、column residual |

### 8.2 NH、水平算子和时间步

| 文件/过程 | 当前语义 | Route 2/替换系数 | 常/变重力 | 上游 → 下游 | 主要风险 | 验证 |
|---|---|---|---|---|---|---|
| [latlon_nh_mod.F90:48](../../src/dynamics/latlon/latlon_nh_mod.F90#L48) `nh_solve` | adv w/Φ→solve→p | 增加 predictor/final 两次 metrics 与 phdry | 同一 solver，仅 metrics 分支 | old/star state → final w,Φ,p,metrics | 调用次序陈旧 metrics | call-order assertion |
| [latlon_nh_mod.F90:66](../../src/dynamics/latlon/latlon_nh_mod.F90#L66) `interp_wind` | 接口 mass flux/velocity | 水平通量已含 a/r；vertical 为 dotΠ | r_ref 无重力分支 | Fmass,pidot,dmg → adv batch | 除错 mass view | solid rotation tracer |
| [latlon_nh_mod.F90:112](../../src/dynamics/latlon/latlon_nh_mod.F90#L112) `calc_adv_lev` | Φ/w 的 flux-form advection | 算法保留；输入 metric-consistent flux/trajectory | r_ref(k) | scaled batch → Φ†,w† | 再独立平流 χ | constant tracer,Φ consistency |
| [latlon_nh_mod.F90:164](../../src/dynamics/latlon/latlon_nh_mod.F90#L164) BC | bottom `w=-advΦ/G` | local `g_s`; top/bottom dotΠ=0 | g 分支 | surface Φ tendency → w BC | sign/地形 | stationary terrain |
| [latlon_nh_mod.F90:184](../../src/dynamics/latlon/latlon_nh_mod.F90#L184) `implicit_w_solver` | `Δπ,ΔΦ,g` shallow matrix | `ΔΠm,Δχ,C` pressure coupling；physical Φ update仍用 g | g,J 分支，C 共用 | predictor state → w,Φ | 因子倒置、index sign | column matrix vs dense solve、acoustic convergence |
| [latlon_nh_mod.F90:332](../../src/dynamics/latlon/latlon_nh_mod.F90#L332) `calc_p` | EOS 用 ΔΦ，half p 插值 | EOS 用 Δχ；half p 从 vertical momentum 顶向下 | g,C,L local | final state → p/p_lev | full/half 不一致 | residual、hydrostatic limit |
| [latlon_nh_mod.F90:311](../../src/dynamics/latlon/latlon_nh_mod.F90#L311) Rayleigh | `z=Φ/G` | `z=r(Φ)-a` | inverse transform branch | Φ,w → damped w | damping height错误 | analytic threshold test |
| [latlon_space_operators_mod.F90:692](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L692) `calc_mf` | `F=Δmg V` | continuity `Fmass=(a/r_ref)ΔΠ V`；momentum view `(r/a)Fmass` | r_ref from selected branch profile | dmg,u,v,r_ref → continuity/tracer/PV | 一 flux 多义 | uniform flow mass budget、PV acceleration |
| [latlon_space_operators_mod.F90:740](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L740) `calc_vor/PV` | radius-a curl；PV denom dmg | curl output乘 a/r_ref，denom ΔΠ | r_ref | u,v,dmg → momentum | pole scaling | solid rotation incl poles |
| [latlon_space_operators_mod.F90:1032](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1032) `calc_coriolis` | Fmass*PV | 改用 momentum flux view；另加 deep tendencies | local/reference r | PV,Fmom,w → du,dv | 额外 a/r | analytic point tendency,AAM |
| [latlon_space_operators_mod.F90:1101](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1101) `calc_grad_ke` | radius-a gradient | output乘 a/r_ref_edge | r_ref | KE → du,dv | 与 vorticity不配对 | kinetic-energy exchange |
| [latlon_space_operators_mod.F90:1234](../../src/dynamics/latlon/latlon_space_operators_mod.F90#L1234) vertical u/v advection | SB81 in mass coord | 保留 dotΠ/ΔΠ；新增 `-uw/r,-vw/r,-2Ωw cosφ` | r | pidot,u,v,w → du,dv | 插值不守能 | tendency component budget |
| [latlon_time_schemes_mod.F90:148](../../src/dynamics/latlon/latlon_time_schemes_mod.F90#L148) `update_state` | 更新 mgs 后 mg/dmg/ph | 更新 Πs 后 mg/dmg；metrics/phdry/ph 在正确 stage 重算 | metrics分支 | dtend → new state | 重算过早或两次 | stage consistency assertions |

### 8.3 PGF、physics、I/O

| 文件/过程 | 当前语义 | Route 2 | 上游 → 下游 | 风险 | 验证 |
|---|---|---|---|---|---|
| [latlon_pgf_mod.F90:40](../../src/dynamics/latlon/pgf/latlon_pgf_mod.F90#L40) dispatch | swm/lin97/ptb | deep 强制新 `deep_mass` kernel；浅不变 | full state/metrics → du,dv | 用户选到未转换 PGF | init cross-check |
| [latlon_pgf_lin97_mod.F90:23](../../src/dynamics/latlon/pgf/latlon_pgf_lin97_mod.F90#L23) lin97 | 斜层面 Φ/Exner cancellation | 只复用取点/stencil；按 Wood `p+Gr` paired form 重推 | p,Π,r,Gr,Φ,L → momentum | 常 g 下误把 Gr=Φ | variable-g terrain rest |
| [latlon_pgf_ptb_mod.F90:61](../../src/dynamics/latlon/pgf/latlon_pgf_ptb_mod.F90#L61) ptb | mg 同时作 reference pressure/mass | reference 拆为 Πm_ref,πh_ref,χ_ref,Φ_ref | bkg → perturbation PGF | cancellation失效 | balanced zonal/rest |
| [physics_types_mod.F90:59](../../src/physics/physics_types_mod.F90#L59) state | p/dp/dp_dry/omg/z | physics API 保持物理压力与米制高度；不暴露 Πm 为 pressure | dynamics → schemes | 单位相同掩盖语义错 | coupling contract test |
| [latlon_dp_coupling_mod.F90:90](../../src/physics/latlon_dp_coupling_mod.F90#L90) d2p | `dp_dry=dmg,z=Φ/G,rhod=dp/g/dz` | `dp_dry=Δπdry,z=r-a,rhod=ΔΠ/Δχ,omg=dπh/dt` | phdry,metrics → CAM/simple | physics column mass错 | identity/no-physics roundtrip |
| [latlon_dp_coupling_mod.F90:239](../../src/physics/latlon_dp_coupling_mod.F90#L239) p2d | `dps/dt→dmgsdt` 直接复制 | fixed surface geometry 下 `dΠs/dt=J_s dπh,s/dt`；一般式包含 metric tendency | physics tendency,J_s → Πs tendency | surface mass source不守恒 | prescribed heating/moist source budget |
| [latlon_physics_mod.F90:224](../../src/physics/latlon_physics_mod.F90#L224) physics mgs update | 直接把 physics `dmgsdt` 加到 mgs，再重算 mg/dmg/ph | 先把 `dπs/dt` 映射成 `dΠs/dt`；重算 Π/metrics/phdry/ph 的完整链 | physics tendency,J_s → new state | stage 中 metrics 陈旧 | split vs unsplit physics budget |
| [latlon_initial_mod.F90:275](../../src/utils/latlon/latlon_initial_mod.F90#L275) initial read | `z*G→gz`，mgs 默认 shallow dry pressure，随后 mg/dmg/ph | `z→Φ` 用重力律；schema 指定 legacy/native；legacy 走 Φ-first `π→Π` | initial file → dstate | 无 tag 的 Pa 值无法判义 | legacy conversion/round-trip |
| [latlon_restart_mod.F90:87](../../src/utils/latlon/latlon_restart_mod.F90#L87), [224](../../src/utils/latlon/latlon_restart_mod.F90#L224) restart | 按 field `restart` flag 自动写读 | 写 coordinate schema 与 A_M/B_M；native deep 严格校验，旧 restart 显式转换 | restart file → state | 诊断字段成为第二 truth | continuous/split bitwise |

## 9. `gmcore_deep_control` 分类结论

该目录当前有大量未提交文件，以下行号针对审计时工作树快照。

### 9.1 可直接复用（只限小段纯公式/循环骨架）

| 位置 | 可复用内容 | 使用条件 |
|---|---|---|
| [formula_mod.F90:193](https://github.com/ligeer76/gmcore_deep_control) | 反平方重力 `z↔Φ`、`Φ→r`、`r→g` 纯公式 | 移入唯一 metrics 模块；增加常重力分支、`Φ<Ga` 检查和单元测试 |
| [nh_mod.F90:504](https://github.com/ligeer76/gmcore_deep_control) | Rayleigh 阈值使用 geometric height 的思路 | 调用统一 `r_from_phi`，不复制分散公式 |
| [nh_mod.F90:587](https://github.com/ligeer76/gmcore_deep_control) | half pressure 从 top 向下的循环、halo 时机 | integrand 全部换成 Route 2 vertical momentum residual |
| [operators_mod.F90:1277](https://github.com/ligeer76/gmcore_deep_control) | 由 `gz=Φ` 直接诊断接口/full 半径及位置插值的框架 | `r` 后还需同源诊断 `g,C,J,χ`；水平首版用 reference layer metric |

### 9.2 思路可保留，但必须按 `Πm/χ` 重新推导

| 位置 | 保留的思路 | 必须推翻的公式 |
|---|---|---|
| [nh_mod.F90:314](https://github.com/ligeer76/gmcore_deep_control) | predictor 时冻结 metric、Thomas 只解 w | `factor_r=(a/r)^2` 的乘除、EOS 的 `Δgz`、matrix 的 shallow `dmg` |
| [nh_mod.F90:359](https://github.com/ligeer76/gmcore_deep_control) | 垂直 curvature/NCT 的位置和符号 | 插值、tendency 分组、与 implicit RHS 的去重 |
| [operators_mod.F90:1154](https://github.com/ligeer76/gmcore_deep_control) | 水平 `-uw/r,-vw/r,-2Ωw cosφ` 的结构 | compile-time `USE_DEEP_ATM`、杂散 debug、未配对能量插值 |
| [operators_mod.F90:1344](https://github.com/ligeer76/gmcore_deep_control) | 不改底层 operator、在调用点处理 metric | “按 field loc 统一乘/除”方法；每类 operator 要单独推导 |
| [pgf_lin97_mod.F90:93](https://github.com/ligeer76/gmcore_deep_control) | lin97 stencil 可作为深 PGF 的取点模板 | 对最终 PGF 统一外乘 `a/r`，没有 `Gr` 与 `J` |
| [hybrid_coord_test_mod.F90:1707](https://github.com/ligeer76/gmcore_deep_control) | Gauss 积分和 reduced-radius 测试素材 | 仍以 shallow mass 解释的 integrand；需按 `dΠ=Jdπ` 重写 |

### 9.3 与 Route 2 冲突，应废弃

| 冲突 | 证据 | 原因 |
|---|---|---|
| `dmg` 仍等于 `Δπh` | [operators_mod.F90:237](https://github.com/ligeer76/gmcore_deep_control) 仍做 `ph += dmg*(1+qm)` | Route 2 必须 `dmg=ΔΠm`，先经 `1/J` 诊断 dry pressure |
| 密度仍用 `ΔΦ` | [operators_mod.F90:385](https://github.com/ligeer76/gmcore_deep_control) | 应为 `ΔΠm/Δχ` |
| 常重力从 `dmg/rhod` 循环重建 r | [operators_mod.F90:1293](https://github.com/ligeer76/gmcore_deep_control) | 时间步产生循环依赖；GMCORE 应优先 `Φ→r` |
| solver 中 `(a/r)^2` 同时充当 g、pressure metric、EOS 修正 | [nh_mod.F90:318](https://github.com/ligeer76/gmcore_deep_control)、[351](https://github.com/ligeer76/gmcore_deep_control)、[425](https://github.com/ligeer76/gmcore_deep_control) | 混淆 `g,C,J,dχ/dΦ`，且没有改变 mass coordinate |
| full pressure EOS 仍用 `Δgz` | [nh_mod.F90:567](https://github.com/ligeer76/gmcore_deep_control) | Route 2 必须用 `Δχ` |
| 质量诊断乘物理面积再除局地 g | [gmcore_mod.F90:428](https://github.com/ligeer76/gmcore_deep_control) | `Πm` 已把 `r^2` 几何吸收；正确质量为 `ΣA_aΔΠ/G` |
| ptb 中 pressure 项乘 `a/r`、Φ 项除 `a/r` | [pgf_ptb_mod.F90:169](https://github.com/ligeer76/gmcore_deep_control) | 没有 Wood 的 paired `Gr` 变换，变重力下不闭合 |
| 多个可独立组合 deep 开关 | [namelist_mod.F90:64](https://github.com/ligeer76/gmcore_deep_control)、[463](https://github.com/ligeer76/gmcore_deep_control) | 能运行出不完整方程组；Route 2 只暴露 coherent switch |

### 9.4 尚未覆盖

问题样本未形成以下闭合实现：`A_M/B_M` 生成；`ph_dry`；`χ,C,J` 数据流；`πh↔Πm` restart conversion；`dotΠm` 与 physical `omg` 拆分；连续 flux 与 momentum flux 拆分；Wood `Gr` PGF；physics 的 `dp_dry,z,rhod` 新语义；浅分支 bitwise gate；Route 2 dry mass/energy/AAM 的一致预算。

## 10. Physics、输出、restart 与诊断预算

### 10.1 Physics contract

physics 保持传统物理量，不要求 CAM/simple physics 理解 `Πm`：

```text
p, p_lev, ps       = physical total hydrostatic pressure ph
dp_dry             = ph_dry_lev(k+1)-ph_dry_lev(k)
omg                = d(pi_h)/dt, not dotPi_m
z, z_lev, zs       = r(Phi)-a, in m
dz                 = r_lower-r_upper with positive convention
rhod               = DeltaPi_m/DeltaChi
```

当前 coupling 的 `dp_dry=dmg`、`z=gz/g`、`rhod=dpdry/(g dz)` 集中在 [latlon_dp_coupling_mod.F90:90](../../src/physics/latlon_dp_coupling_mod.F90#L90)，应一次性改完，不能分阶段留下混合 contract。

physics 返回的 surface pressure tendency 是 `dπh,s/dt`。第一版固定地形下 `r_s,J_s` 不随时间，转换为

\[
\frac{d\Pi_{m,s}}{dt}=J_s\frac{d\pi_{h,s}}{dt}.
\]

若以后地表移动，必须加入 `π→Π` 映射对几何的偏导项。physics 对 conserved `θm`/tracer 的 mass weighting 仍用 `ΔΠm`；thermodynamic Exner 和 saturation 使用 physical `ph/p`。

### 10.2 输出和 restart

新增输出：`ph_dry(_lev)`, `r(_lev)`, `chi(_lev)`, `cap_c(_lev)`, `jac(_lev)`, `dchi`, `pidot_lev`；`Gr` 可按需输出但不必长期存储。字段属性必须说明：

- `mg/dmg/mgs` 的坐标 schema；
- `gz` 为 geopotential `m2 s-2`；
- `r,z` 分别为 planet-center radius 与 geometric height；
- `ph_dry/ph` 的 dry/total 区别。

native deep restart 至少保存预报状态 `u,v,w,Φ,θm,Πm,s,tracers` 和 `A_M/B_M` 或其可验证生成信息。推荐同时写：`deep_coordinate_version=2`、gravity law、`G,a,πs_ref`、外部 A_F/B_F hash、内部 A_M/B_M。metrics、`ph_dry/ph,p,rhod` 可重诊断，不作为独立 restart truth。

无 schema 的旧文件默认只允许显式 `initial_coordinate='legacy_hydrostatic_pressure'` 转换，禁止按 Pa 单位猜语义。restart 连续跑与中断重启必须在相同 MPI 分解下位级一致；不同分解至少达到预算容差。

### 10.3 守恒诊断

- dry mass：`Md=Σ area_cell(k-independent)*ΔΠm/G`；
- kinetic：真实层质量权 `area_cell*ΔΠm/G` 乘 `(u²+v²+w²)/2`；
- potential：同一 mass weight 乘 `Φ`；
- internal energy：沿用 EOS，但 mass weight 改为 `ΔΠm/G`；
- axial angular momentum：`[Ωr²cos²φ+u r cosφ] dM`，必须用 local physical r；
- 输出 `du/dt` 的 PGF、traditional Coriolis、NCT、curvature、horizontal/vertical advection；`dw/dt` 的 pressure、gravity、NCT、curvature、advection、damping。

能量诊断中需要 physical r 不代表连续方程再乘一次 `(r/a)^2`。

## 11. 分阶段补丁、依赖和验收

每个补丁都必须小于一个可独立审查的语义边界；在前置验收失败时不得进入后续阶段。

| Patch | 文件（首批） | 内容 | 依赖 | 合入门槛 |
|---|---|---|---|---|
| P01 开关与公式 | `namelist_mod.F90`, `const_mod.F90`, 新 `deep_atmosphere_metrics_mod.F90` 与 `deep_atmosphere_metrics_test_mod.F90`, 根 `CMakeLists.txt` | coherent switches；常/变重力 `Φ↔r,g,C,J,χ` | 无 | deep=false 原测试位级；解析公式与数值导数测试全过 |
| P02 状态结构 | `latlon_dynamics_types_mod.F90` | metrics、`ph_dry`、`pidot` 字段和 metadata；不接时间步 | P01 | build/allocation/halo；无输出时浅结果不变 |
| P03 深 hybrid 初始化 | `vert_coord_mod.F90`, `hybrid_coord_mod.F90`, 新 `deep_mass_coord_mod.F90`, `prepare_mod.F90`, `latlon_bkg_mod.F90`, initial reader | A_F/B_F 有效转换、Appendix C、Φ-first legacy conversion、A_M/B_M | P01–02 | round-trip、单调、Earth/reduced-radius reference；MPI确定性 |
| P04 mass/pressure 拆义 | `latlon_space_operators_mod.F90`, time/physics prepare call sites | `mg/dmg/mgs=Πm`；metrics；`ph_dry→ph`；`calc_gz` 限初始化 | P03 | 每 stage invariants、dry/wet column test、无 `ph=mg` 依赖 |
| P05 垂直 NH closure | `latlon_nh_mod.F90`, solver unit driver | `Δχ` EOS、`C` pressure coupling、三对角、final metrics、top-down p_lev、Rayleigh | P04 | matrix=dense、1D acoustic convergence、hydrostatic column rest、positive p/rho |
| P06 连续与 advection | `latlon_space_operators_mod.F90`, `latlon_adv_batch_mod.F90` call wrappers, `latlon_gmcore_mod.F90` | Fmass、Fmom view、metric velocity/CFL、dotΠ/B_M、surface tendency | P03–05 | global dry mass roundoff、constant tracer、top/bottom dotΠ=0 |
| P07 full momentum | space operators、dynamics type tendency fields、NH RHS | `uw/r,vw/r`、完整 Coriolis、vertical curvature；预算输出 | P05–06 | pointwise analytic tendencies、energy exchange、AAM trend |
| P08 deep horizontal PGF | 新 `pgf/latlon_pgf_deep_mass_mod.F90`, `latlon_pgf_mod.F90`, `src/dynamics/latlon/CMakeLists.txt`, ptb reference structures | Wood paired `p/Gr`、a/r、J/πh cancellation；reference profile split | P03–07 | flat/terrain rest；constant/variable g；balanced zonal wind |
| P09 physics/I/O/restart | `physics_types_mod.F90`, `latlon_dp_coupling_mod.F90`, physics caller, initial/output/restart | physical contract、schema、conversion、diagnostics | P04–08 | no-physics identity、physics column budget、restart equivalence |
| P10 system validation | test drivers/configs/CI | Earth 100 km、reduced radius、terrain、acoustic、conservation | 全部 | 下节门槛全部通过 |

### 11.1 第一批实际代码提交的精确范围

第一批只做 P01，不碰 `mg/ph/NH` 语义：

1. [namelist_mod.F90](../../src/utils/namelist_mod.F90) 添加两开关、合法性检查、打印和 attributes。
2. 新建 `src/dynamics/deep_atmosphere_metrics_mod.F90`；不把函数散入 `formula_mod`。
3. 在根 [CMakeLists.txt:285](../../CMakeLists.txt#L285) 的 `target_sources(gmcore)` 登记新模块。
4. 新建 `src/dynamics/deep_atmosphere_metrics_test_mod.F90` 纯公式单元测试，覆盖 `z={0,80km,100km}`、Earth 与 `a=100km`，检查：

```text
r(phi(r)) == r
dchi/dr == C
dchi/dphi == J
dphi/dchi == 1/J
J_const == (r/a)^2
J_inverse_square == (r/a)^4
```

5. 两套现有浅大气 smoke/regression 用 `deep_atmosphere=.false.` 跑出 bitwise 相同 history/restart。

这样首批提交没有半成品方程进入时间步，review 可以只判断符号与 guard。

## 12. 最低验证矩阵与数值门槛

| 测试 | 配置/观测量 | 最低门槛 |
|---|---|---|
| 浅大气回归 | deep=false，原 Earth cases | history/restart bitwise；性能差异在噪声内 |
| 几何 unit | constant/inverse-square，Earth/100km/reduced-a | inverse 相对误差 `<=1e-13`；finite-difference derivative `<=1e-9` |
| `π↔Π` | analytic columns + real reference column | abs `<=1e-6 Pa`、rel `<=1e-12`；所有 layer positive |
| A/B | Earth 100 km + Yessad `a=100km` 表 | reference levels 在 quadrature 容差内；allowed surface range 单调 |
| 静力平地 | dry isothermal/stratified, u=v=w=0 | w/PGF tendency 接近 roundoff；无 pressure drift |
| 静力地形 | constant g 与 variable g | lin97/deep PGF cancellation 随分辨率收敛；不以 Φ 代 Gr |
| 1D acoustic | 无水平变化，多个 dt/dz | 二阶/预期阶收敛；matrix 与 dense reference 一致；p,rho 正 |
| deep zonal balance | Wood/White-Staniforth 类解析平衡 | tendency 随网格收敛；u/v/w 分项闭合 |
| solid-body/advection | 多高度层、跨极 | tracer mass roundoff；phase/error 符合原 scheme；CFL 使用 local length |
| reduced radius | `a=100 km`，常/变 g | 深效应放大但稳定；A/B 与 Appendix C 同量级 |
| dry mass | 无 source 长积分 | `ΣAΔΠ/G` 变化接近并行归约 roundoff |
| energy | 无 damping/source | 总能 drift 不劣于预定基准；curvature/NCT 交换项相消 |
| AAM | 无 torque | AAM drift 给出 resolution/dt convergence |
| physics coupling | simple/CAM dry + moist | physical dp,z,rho contract；column source 与 Π tendency 一致 |
| restart | continuous vs split | 同分解 bitwise；不同分解在守恒容差内 |

每项先跑 shallow/deep constant-g，再跑 deep variable-g。常重力通过不能替代变重力测试，因为只有后者能暴露 `Gr` 与 `Φ` 混用。

## 13. 已知风险与实施时的硬性检查

1. **初始化顺序**：`vert_coord_init` 早于初值 `Φ`；必须有 post-IC finalize，不可在早期伪造 `A_M/B_M` 后忘记更新 mesh level weights。
2. **单位相同、语义不同**：`πh` 与 `Πm` 都是 Pa。靠类型名/metadata/schema guard，而不是单位，防止误接。
3. **full/half pressure**：基座当前用插值；实现必须用 vertical momentum 重建并保留 residual，不能照文字假设“已经存在”。
4. **质量通量复用**：连续 flux 含 `a/r`，momentum flux 不含；这是 P06 必须由类型/命名体现的接口不变量。
5. **湿质量**：先完成 constant-composition/dry closure，再接湿 physics；但字段设计一开始保留 `ph_dry`，避免二次破坏 ABI。
6. **极区**：第一版 `r_ref(k)` 水平常量使现有 zonal sum 安全；切换 3-D r 前必须单列 polar metric review。
7. **top pressure**：`ptop` 是 physical pressure；`Πtop=πtop` 是初始化 anchor，不能用 `Πm,s` 的 hybrid top 值代替物理 `p_lev(1)`。
8. **positivity**：每个 stage 检查 `ΔΠ,Δχ,J,C,g,p,rho>0`；不要等 NaN 扩散到 Thomas solver。
9. **禁止 χ advection**：代码中只能存在 `Φ` advection；任何新 `adv_chi` 字段都应在 review 中拒绝。
10. **禁止时间步迭代求 r**：正常步只做 `Φ→r`；Yessad iteration 的 API 标记 initialization-only，不能从 operator/solver 调用。

## 14. 最终实施判据

Route 2 的垂直闭合完成，不以“能运行”为标准，而以以下同时成立为标准：

- `mgs/mg/dmg` 的唯一深语义是 `Πm,s/Πm/ΔΠm`；
- 任意干柱中 `ph_dry` 由 `1/J` 诊断，且不等同 `mg`；
- `rho_d=ΔΠm/Δχ`，solver/EOS 不再以 `ΔΦ` 当体积坐标；
- pressure force 使用 `C ∂p/∂Πm`，位势更新使用 `g w`；
- `dχ/dΦ=J` 在代码和测试中方向正确；
- final state 顺序严格为 `w→Φ→r→χ→p`；
- continuous dry mass 使用 `ΣA_aΔΠ/G` 守恒；
- variable-g PGF 显式使用 `Gr`，不以 `Φ` 代替；
- physics 只收到 physical pressure、geometric height 和 dry density；
- shallow branch 位级回归通过。

在这些判据之前，不应把问题样本中的任何“大块 deep diff”合入 upstream。
