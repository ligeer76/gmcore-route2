# GMCORE Route 2 第一版实现记录

本分支按 `GMCORE_Route2_implementation_report.md` 实现第一版可编译源码骨架。浅大气路径保持默认；仅当

```fortran
deep_atmosphere       = .true.
deep_variable_gravity = .false.  ! 或 .true.
```

时启用 Route 2。第一版要求 `nonhydrostatic=.true.`、`nlev>1`、`vert_coord_scheme='hybrid'`。

## 已接入

- `gz/gz_lev` 保持物理位势 `Phi`；统一模块诊断 `r,chi,g,C,J,DeltaChi`，`chi` 不参与独立输送。
- `mgs/mg/dmg` 深分支语义改为 `Pi_m,s/Pi_m/DeltaPi_m`；外部 `hyai/hybi` 保留，内部生成并只使用 `A_M/B_M`。
- 初值按 `pi_h -> Pi_m` 柱积分转换；用面积加权参考柱确定全局 `A_M/B_M`，随后对 `Phi`、`DeltaPi theta_m`、`DeltaPi q` 和 C-grid 风作显式垂直重映射。
- 新增 `ph_dry/ph_dry_lev`，普通干静力压力不再与 `mg/mg_lev` 混用；总静力压仍由 `ph/ph_lev` 提供。
- `rho_d=DeltaPi_m/DeltaChi`；连续/示踪通量和 momentum-PV 通量分离；trajectory/CFL 使用 `(a/r_ref)V`。
- 径向涡度、KE 梯度、完整曲率和非传统 Coriolis 项按各自算子接入。
- 新增 Route 2 PGF，显式区分 `J`、物理位势 `Phi` 与几何项 `G*r`。
- 非静力垂直闭合使用 `DeltaPi_m/DeltaChi/C` 三对角矩阵；最终更新 `Phi` 后精确重诊断 metrics 和 EOS pressure；`p_lev` 从垂直动量顶向下重建。
- physics 接口继续接收物理 `p/ph`、普通 `dp_dry`、几何 `z/dz` 和 `rho_d`；surface `dpi_s/dt` 通过地表 `J_s` 转成 `dPi_m,s/dt`。
- restart 写入坐标版本、重力开关、`A_M/B_M` 与固定水平参考半径，并在读取时检查版本。

## 第一版保留项

- 尚未执行报告 P01--P09 的数值验证矩阵；本次只做了完整编译/链接检查。
- `omg` 当前使用 `dotPi_m/J` 的瞬时一致转换作为过渡诊断；后续验证阶段应升级为由 `pi_h` tendency/一致输送直接诊断。
- 高阶 Laplacian、滤波和各 damping operator 的逐阶深大气 metric 重标定留到专门的稳定性阶段，不能通过全局替换半径完成。
- PGF 的 hydrostatic-rest、陡地形和 variable-g well-balanced 性质需要报告所列专门试验后再定离散细节。

## 编译状态

在 macOS arm64、GNU Fortran 15.2、OpenMPI 5.0.9、串行 NetCDF 配置下，以下目标已成功生成：

- `gmcore_driver.exe`
- `gmcore_prepare.exe`
- `gmcore_adv_driver.exe`

这不等同于数值验证通过。
