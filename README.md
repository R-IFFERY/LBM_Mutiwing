# LBM_service

二维 LBM 翼型/多翼型仿真程序，使用 `Fortran + MPI + OpenACC + CUDA` 实现，支持两种运行模式：

- 离线模式：从 `motion_params.dat` 读取运动参数
- 在线模式：通过 ZeroMQ 从 Python 或上位机实时发送控制指令

当前代码默认参数下：

- 翼数量：由 `wing_count` 指定，当前为1
- 物面边界条件：IBM (`bc_num=4`)
- 最外层请求范围：`[-36,24] × [-16,16]`；实际节点范围会随间距对齐
- 六层嵌套网格，间距从外到内为 `0.32、0.16、0.08、0.04、0.02、0.01`
- 外三层固定，内三层默认随翼型共同平移；最细层初始 `[-1,2] × [-1,1]`
- 流体特征速度：`UU=0.02`
- 最细层仿真时间步：`dt = mesh_min_scale * UU = 0.0002`，力输出与在线接口使用此时间步；离线运动文件自动插值到此时间步

六层实际范围、边界对齐、跟随算法、输出及续算说明见 [NESTED_GRID.md](./NESTED_GRID.md)。

离线运动文件名不再要求包含 `k...st...`。流场在 `t=30、31、32、33、34、35` 自动各保存一次，
时间单位与运动文件第一列相同；运动数据必须覆盖所需保存时刻。当前时间步下对应
`F150000.dat、F155000.dat、F160000.dat、F165000.dat、F170000.dat、F175000.dat`。

间距为 `0.02` 时生成的续算文件不能直接用于当前网格，需重新初始化流场。
连接强化学习时，发送端轨迹采样时间点须与 `0.0002` 对齐；配套 `flapping_wing_agent/config/config.py` 的 `PHYSICS_CONFIG['dt']` 可设为 `0.0002`。该 Python 项目不在本仓库，本次未修改。

## 1. 目录与主要文件

- `main.f90`：主程序入口、全局参数
- `mode.f90`：离线运动参数读取、在线目标构造、输出目录管理
- `driver.f90`：在线 ZeroMQ 驱动
- `zmq_comm.f90`：ZeroMQ 协议解析与回复
- `solution.f90`：主求解流程、力输出、流场输出
- `nested_grid.f90`：嵌套层推进、时空插值、MRT 分布函数转换和细到粗回传
- `nested_io.f90`：去除覆盖区的多层流场输出、移动网格续算文件
- `airfoil.f90`：边界读取与翼型几何更新
- `boundary_condition.f90`：浸没边界、受力和力矩计算
- `motion_params.dat`：离线模式运动输入
- `boundary.dat`、`boundary1.dat`：第 1/第 2 个翼的边界点

## 2. 编译

项目当前 `Makefile` 使用：

- 编译器：`mpif90`
- OpenACC：`-acc`
- GPU：`-gpu=deepcopy -cuda`
- CUDA 库：`cublas`、`cusolver`
- ZeroMQ：`-lzmq`

编译命令：

```bash
make
```

清理：

```bash
make clean
```

### IBM 工作区与显存

启动后，MPI 0 号进程按实际翼数一次性分配 Wu 浸没边界法的主机数组、GPU 数组和 cuSOLVER 工作区。离线迭代和在线各回合共用这块空间。在线 `RESET` 和 `RESET_STATE` 会保留工作区，程序正常退出时释放它。

- 正式运动的每一步都重建邻域、插值矩阵、扩散矩阵和耦合矩阵，并执行双精度 LU 分解。GPU 并行搜索各段的四个索引边界，保留距离恰好为 2.5 格的节点。CPU 复用最细层的 `body` 数组，依次按边界段、`i`、`j` 去重，共享节点由最先访问它的翼计入受力。每个翼的范围表为 204 × 4 个整数，约 3.2 KiB。
- 在线静置首步一定重建。后续仅在各翼姿态、位移及网格原点和间距完全一致且节点列表有效时复用邻域、插值与扩散矩阵、LU 因子和主元。每步仍读取最新流速，计算两个方向的右端项，求解并更新力和流场。移网格或读入续算文件会清空关联节点。每次重置和转入正式运动时都会重新计算。
- 单 MPI 进程跳过 Wu 求解中多余的广播和设备同步。多进程保留原来的通信。

每个边界段沿每个坐标方向最多覆盖 6 个节点，含距段中点恰好为 2.5 个网格间距的端点。容量上限为 `36 × (boundary_points_per_wing - 1) × wing_count`。单翼 205 个边界点对应 7,344 个关联节点的预留容量，求解工作数组在主机和 GPU 上各约 23.5 MiB，另有流场、节点编号和库运行时开销。两块主要矩阵的容量随翼数的平方增长，与时间步数和回合数无关。改变翼数后需要重新编译。

可用以下命令检查工作区的生命周期。测试使用 NVHPC 的 OpenACC 内存日志，检查两次在线重置之间复用同一组矩阵、求解过程中无重复的数据映射，以及停止时释放工作区。

```bash
python3 tests/run_gpu_online_smoke.py --check-ibm-workspace
```

在能导入配套 `flapping_wing_agent` 客户端的 Python 环境下，可用以下命令检查两次在线重置的邻域重建、LU 分解和逐步求解次数。

```bash
python3 tests/run_gpu_online_hold.py --check-ibm-cache
```

## 3. 运行方式

### 3.1 离线模式

离线模式是默认模式，不需要设置环境变量：

```bash
mpirun -np 1 ./exe
```

离线模式从 `motion_params.dat` 读取运动参数。

注意：

- 现在离线模式下，`motion_params.dat` 中的 `x/y` 位置按绝对位置解释
- 不会再额外叠加初始偏移

### 3.2 在线模式

在线模式通过环境变量启用：

```bash
export LBM_MOTION_SOURCE=ZMQ
export LBM_ZMQ_ENDPOINT=tcp://*:5555
mpirun -np 1 ./exe
```

如果想从在线模式切回离线模式，在当前终端执行：

```bash
unset LBM_MOTION_SOURCE
unset LBM_ZMQ_ENDPOINT
mpirun -np 1 ./exe
```

或仅对单次命令临时取消：

```bash
env -u LBM_MOTION_SOURCE -u LBM_ZMQ_ENDPOINT mpirun -np 1 ./exe
```

## 4. 关键参数

### 误差统计频率

离线和在线正式运行共用 `main.f90` 中的 `error_report_interval=100`。所有 MPI 进程只在第 100、200、300… 步推进前计算速度场相对误差，由 0 号进程在该步推进后打印。每次统计仍使用当前速度与上次更新时保存的速度，沿用原有误差定义。调整间隔时请使用正整数并重新编译。

在线静置初始化期间按同一间隔显示进度，跳过误差统计。正式运动从第 1 步重新计数，同一回合内的多次 `STEP` 或 `TRAJECTORY` 接续计数。误差只用于日志，流场推进、翼型受力和运动输出仍逐步执行。

### 平移运动模式：受力驱动 / 预设位置

`main.f90` 中的开关为：

```fortran
logical :: solve_dynamic_equations=.true.
logical :: solve_vertical_dynamics=.true.
```

- `solve_dynamic_equations` 控制水平方向，`solve_vertical_dynamics` 独立控制竖直方向，默认均为 `.true.`。
- `.true.`：该方向从静止开始，根据所有翼在该方向的合力计算共同速度和位移。
- `.false.`：该方向的位置、速度和加速度继续使用运动输入。

也可以在启动时覆盖开关，无需重新编译；只在启动时选择，不能在运行中切换：

```bash
LBM_SELF_PROPELLED=1 LBM_VERTICAL_SELF_PROPELLED=1 mpirun -np 1 ./exe  # 两方向均由受力决定
LBM_SELF_PROPELLED=1 LBM_VERTICAL_SELF_PROPELLED=0 mpirun -np 1 ./exe  # 水平自推进，预设升沉
LBM_SELF_PROPELLED=0 LBM_VERTICAL_SELF_PROPELLED=1 mpirun -np 1 ./exe  # 预设水平，竖直受力运动
LBM_SELF_PROPELLED=0 LBM_VERTICAL_SELF_PROPELLED=0 mpirun -np 1 ./exe  # 两方向均预设
```

两个环境变量均接受 `TRUE/FALSE`。离线和 ZeroMQ 在线模式均支持。
`LBM_SELF_PROPELLED` 仍只控制水平运动；需要两方向都预设时，必须同时关闭竖直开关。

受力驱动时，各翼在启用的方向上采用相同平移量，保持该方向的初始相对位置，每片翼使用相同的 `solid_den` 和 `area_airfoil`。
闭合翼型的总质量为 `wing_count * solid_den * area_airfoil`（二维单位展向长度），
非闭合边界使用 `wing_count * solid_den`。质量还没有包含额外机身或载荷。
使用 IBM 原始格子力计算加速度，再以每个最细层时间步更新运动；不会将输出力系数直接当作力。
当前步的力决定下一步运动，位置增量为 `v*dt + 0.5*a*dt^2`，速度增量为 `a*dt`。

离线受力运动保留文件第一行各翼对应方向的绝对位置作为初始位置。
水平开关开启时，之后忽略 `x/xv/xa`；竖直开关开启时，之后忽略 `y/yv/ya`，不再叠加预设升沉。
在线受力运动采用 `wing_initial_x_origin/spacing` 和 `wing_initial_y_origin` 作为初始位置，
分别忽略启用方向上的 `STEP dx_velocity/dy_velocity`。
启用方向的初始平移速度为零，合力保留符号。俯仰始终按输入执行，远场来流条件沿用原设置。
竖直运动使用流体竖直合力，不会额外加入重力、重量或独立浮力项。

默认六层网格的外三层固定、内三层共同跟随；移动网格时各层间距和时间步不变。
`LBM_FOLLOW_MESH=0` 可关闭网格跟随，固定全部六层。该开关独立于两个方向的运动开关。
当前范围支持向左移动8个单位；向右8个单位会超出固定第3层，不能由跟随算法自动扩大。
跟随范围和算法详见 [NESTED_GRID.md](./NESTED_GRID.md)。

续算文件记录运动模式和质量参数；模式不同或自推进质量不匹配时拒绝续算。
当前存档版本为5，保存运动开关、跟随开关、实际网格原点和跟踪状态。原四层存档不能用于六层续算。

### 其他参数

下面几个参数定义在 [main.f90](./main.f90)：

```fortran
parameter (wing_count=1)
parameter (mesh_max_scale=0.32d0)
parameter (wing_initial_x_origin=0.0d0)
parameter (wing_initial_x_spacing=1.5d0)
parameter (wing_initial_y_origin=0.5d0)
parameter (output_stride_x=2,output_stride_y=2)
```

含义：

- `wing_count`：翼数量
- `mesh_max_scale`：最外层网格尺寸
- `mesh_min_scale`：由层数推导的最细层网格尺寸，目前为 `0.01`
- `wing_initial_x_origin`：在线模式下第 1 个翼的基准 `x`
- `wing_initial_x_spacing`：在线模式下相邻翼的基准 `x` 间距
- `wing_initial_y_origin`：在线模式下所有翼共同的基准 `y`
- `output_stride_x/y`：流场输出抽样步长，只影响输出密度，不影响求解

说明：

- 在线模式下，控制输入中的 `sa/sb` 是相对位移，程序会在内部叠加上述基准偏移
- 离线模式下，`motion_params.dat` 里的 `sa/sb` 按绝对位置解释

## 5. 离线输入：motion_params.dat

### 5.1 格式

每一行表示一个时刻的运动参数。

以 `wing_count=2` 为例，每行共 `19` 列（当前源码默认1翼，使用10列）：

```text
time
wing1_angle wing1_omega wing1_omgac wing1_x wing1_xv wing1_xa wing1_y wing1_yv wing1_ya
wing2_angle wing2_omega wing2_omgac wing2_x wing2_xv wing2_xa wing2_y wing2_yv wing2_ya
```

也可以写成单行形式：

```text
t  a1 om1 aa1 x1 xv1 xa1 y1 yv1 ya1  a2 om2 aa2 x2 xv2 xa2 y2 yv2 ya2
```

### 5.2 说明

- 第 1 列：时间
- 每个翼后续 9 列依次为：
  - `angle`
  - `omega`
  - `omgac`
  - `x`
  - `x_velocity`
  - `x_acceleration`
  - `y`
  - `y_velocity`
  - `y_acceleration`

离线模式下：

- `x`、`y` 为绝对位置
- 程序内部会自动减去在线基准偏移，再进入统一几何更新流程

## 6. 在线接口

在线模式通过 ZeroMQ `REQ/REP` 通讯。

- 求解器端：`REP`
- Python/上位机端：`REQ`
- 必须严格一发一收

### 6.1 支持的命令

#### `RESET`

格式：

```text
RESET 0
```

说明：

- 当前实现要求 `RESET` 时间必须为 `0`
- 每个新 episode 都要先发一次 `RESET`

在线 `RESET` / `RESET_STATE` 默认先进行固定初始姿态的流场初始化：

```bash
export LBM_ONLINE_INITIAL_HOLD_TIME=1
```

源码默认值为 `main.f90` 中的 `online_initial_hold_time=1d0`；设置为 `0` 可关闭。
时间采用现有仿真时间单位，须为最细时间步 `0.0002` 的整数倍。
默认静置期间流场推进 5000 步。
初始化期间翼的初始 x、y 和角度保持固定，平移/角速度及加速度为零，暂不进行受力位移。
完成后保留已推进的流场、恢复原来的两个受力运动开关，才返回正式 `t=0` 的初态。
上位机轨迹仍从 0 开始，无需在输入时间上加 1；初始化不计入训练时间、前进距离或受力平均/奖励。
每次 RESET 都会重新执行该阶段，静置数据不写入正式 `force_episode_*.dat`。
分层网格的时间推进相位会保留，即使静置时长不在最外层同步点结束，也不会把粗层流场重新初始化。
程序刚启动时仍先等待 RESET，以便取得上位机指定的初始位置和姿态。

#### `STEP`

以 `wing_count=2` 为例，格式为：

```text
STEP <target_time> <w1_domega> <w1_dxv> <w1_dyv> <w2_domega> <w2_dxv> <w2_dyv>
```

说明：

- 在线模式传的是速度增量，不是完整状态
- 每个翼 3 个输入量依次是：
  - `domega`
  - `dx_velocity`
  - `dy_velocity`
- 程序会在当前段起点和目标段终点之间构造平滑过渡

时间约束：

- `target_time` 必须是 `0.0002` 的整数倍
- `target_time` 必须不小于当前待推进时刻

例如：

```text
STEP 0.1 0 0 0 0 0 0
```

表示推进到 `t=0.1`，两翼速度增量全为 0。

在线水平自推进可选择在达到前进位移后提前结束当前回合：

```bash
export LBM_STOP_AT_X_DISTANCE=1
export LBM_X_STOP_DISTANCE=10
export LBM_X_FORWARD_DIRECTION=-1
```

源码默认值位于 `main.f90`：`stop_at_x_distance=.false.`、`x_stop_distance=10d0`、
`x_forward_direction=-1`。方向 `-1` 表示负 x 为前进方向；正 x 前进时设置为 `1`。
`LBM_STOP_AT_X_DISTANCE=0` 关闭此判断。只有在线模式且水平自推进开启时生效。

每个最细时间步完成后检查 `方向 × (x - RESET时的x) >= 阈值`；单位是弦长。
检查使用共同平移位移，不受翼间距或移动网格原点影响，累计的是净前进位移而非往返路程。
达到阈值时，即使 `STEP` 的目标时刻更晚，也立即结束该段并返回原格式的 `FORCE`。
回复的时间是实际停止时刻，力和力矩仅平均已经计算的小步，运动状态是停止时刻的状态。
由于按离散时间步判断，位置可能略超过阈值，不会为凑齐阈值插值修改流场。

达到阈值后该回合不再推进，后续 `STEP` 返回 `ERROR x travel limit reached; send SAVE, RESET or STOP`。
仍可发送 `SAVE` 保存停止时的流场、`RESET 0` 开始新回合，或 `STOP` 退出；RESET 会清除到达标记并重置位移基准。
上位机可根据回复中的实际时间和位移判断提前结束，无需修改 `FORCE` 数值个数。

#### `SAVE`

格式：

```text
SAVE
```

或：

```text
OUTPUT
```

说明：

- `SAVE` 保存当前已经完成计算的最新流场
- 不会中断正在执行的 `STEP`
- `RESET` 后不能立刻保存，必须先完成至少一次有效推进，并且不能处于移网格过渡阶段

#### `STOP`

格式：

```text
STOP
```

### 6.2 回复格式

#### 力回复

`RESET` 和 `STEP` 的回复格式：

```text
FORCE <len> <v1> <v2> ... <vN>
```

以 `wing_count=2` 为例，返回数组顺序为：

```text
1.  time
2.  wing1_fx_avg
3.  wing1_fy_avg
4.  wing1_m_avg
5.  wing2_fx_avg
6.  wing2_fy_avg
7.  wing2_m_avg
8.  total_fx_avg
9.  total_fy_avg
10. total_m_avg
11. wing1_x_last
12. wing1_xv_last
13. wing1_xa_last
14. wing1_y_last
15. wing1_yv_last
16. wing1_ya_last
17. wing1_angle_last
18. wing1_omega_last
19. wing1_omgac_last
20. wing2_x_last
21. wing2_xv_last
22. wing2_xa_last
23. wing2_y_last
24. wing2_yv_last
25. wing2_ya_last
26. wing2_angle_last
27. wing2_omega_last
28. wing2_omgac_last
```

说明：

- 力和力矩列是“最近一次参数更新后的整段平均值”
- 运动参数列是“该段最后一步的值”

#### 状态回复

保存流场成功：

```text
STATUS FLOW_SAVED F1001.dat
```

停止：

```text
STATUS STOPPING
```

错误：

```text
ERROR <message>
```

## 7. 输出文件

所有输出都写到新建的运行目录：

```text
output/run_YYYYMMDD_HHMMSS_mmm/
```

最新一次运行目录会记录在：

```text
output/latest_run.txt
```

### 7.1 离线模式输出

- `force.dat`
- `airfoil_motion.dat`
- 固定时刻触发的流场文件：`F<n>.dat`

### 7.2 在线模式输出

- `force_episode_<episode>.dat`
- `airfoil_motion_episode_<episode>.dat`

如果某个 episode 调用了 `SAVE`，程序会自动创建：

```text
output/run_.../episode_<episode>/
```

然后把该回合的流场文件写入其中，文件名保持原样：

```text
F<n>.dat
```

这样不同 episode 即使保存了相同步号的流场，也不会互相覆盖。

## 8. 输出内容说明

### 8.1 force.dat / force_episode_*.dat

每步写一行，当前列顺序为：

```text
time
[每个翼: Fx Fy M]
[总: Fx Fy M]
[每个翼: x xv xa y yv ya angle omega omgac]
```

位置、速度和加速度列均写实际状态，包含水平及竖直受力运动贡献；与该行时间、翼型边界位置一致。

### 8.2 airfoil_motion.dat / airfoil_motion_episode_*.dat

这是当前代码保留的水平方向辅助输出文件，竖直运动状态见 `force.dat`。

当前每个翼只写了 3 列：

```text
time
[每个翼: x_acceleration  x_velocity  x_abs]
```

它不是完整的二维运动状态文件，不能替代 `force.dat` 中的运动参数列。

### 8.3 F<n>.dat

Tecplot 风格流场输出，六层组成21个矩形流场 zone，按移动后的原点输出，粗层被细层覆盖的面积不重复输出，包含：

- `X`
- `Y`
- `U`
- `V`
- `Pressure`
- `Vorticity`
- `body`
- `dvordt`

并在文件末尾追加翼型边界几何。

## 9. Python/上位机接入建议

在线模式推荐交互顺序：

```text
RESET 0
STEP 0.1 ...
如需保存：SAVE
STEP 0.2 ...
如需保存：SAVE
STOP
```

推荐做法：

- 上位机按控制周期发送 `STEP`
- 每次收到 `FORCE` 后再决定是否发送 `SAVE`
- `SAVE` 保存的是该时刻最新完成的流场

## 10. 常见问题

### 10.1 为什么我切不回离线模式？

如果你执行过：

```bash
export LBM_MOTION_SOURCE=ZMQ
export LBM_ZMQ_ENDPOINT=tcp://*:5555
```

那么当前终端会一直保持在线模式，直到你执行：

```bash
unset LBM_MOTION_SOURCE
unset LBM_ZMQ_ENDPOINT
```

### 10.2 为什么 `STEP 0.1` 不是只算一步？

因为内部时间步是：

```text
dt = 0.0002
```

所以从 `t=0` 发送 `STEP 0.1` 会连续推进 500 个小步，然后返回这一整段的平均力结果。

### 10.3 为什么 `SAVE` 有时会失败？

当前代码在移网格后的过渡阶段禁止保存流场。如果收到：

```text
ERROR 当前时刻处于移网格后的过渡阶段，请在下一次 STEP 后再保存流场
```

继续推进一段后再保存即可。

## 11. 当前默认物理/几何设定

当前代码中的默认在线基准位置参数为：

- 第 1 个翼：`x = 0.0`
- 第 2 个翼：`x = 1.5`
- 所有翼：`y = 0.5`

这些参数只作为在线模式的基准位置使用；离线模式以 `motion_params.dat` 中给出的绝对位置为准。
