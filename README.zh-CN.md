# Selene 蛋白质设计平台

<p align="center">
  <img src="docs/selene-home.jpg" alt="Selene 主页" width="780">
</p>

本地可运行的完整蛋白质设计平台，整合：

- **RFD4-Proteina**：根据底物与热点原子从头生成结合蛋白
- **OpenFold3 (OF3)**：对生成蛋白进行独立复折叠验证
- **AutoDock Vina**：对候选蛋白与底物/类似物进行分子对接
- **3Dmol.js**：网页端 3D 分子交互可视化与原子点选

前端为暗色简约单页应用，后端为 FastAPI 服务，所有结果均来自真实模型运行。

## 启动

```bash
cd /home/yy/selene/protein-platform
./start.sh
# 访问 http://127.0.0.1:8765
```

后台启动：`nohup ./start.sh > /tmp/platform.log 2>&1 &`

## 使用流程

1. **上传底物**：支持 SDF / MOL / MOL2 / SMILES 小分子，或 PDB / mmCIF 生物大分子。
2. **选择热点**：开启“热点点选”后，在 3D 结构中点击原子；热点原子写入 RFD4 的 `C_HOT` 条件。
3. **生成设置**：设置最小/最大氨基酸数、生成条数、随机种子。
4. **生成与复折叠**：RFD4-Proteina 生成候选蛋白，随后 OpenFold3 复折叠；页面实时显示阶段进度与预计剩余时间。
5. **结果筛选**：查看未知残基、CA 步长、界面埋藏面积 BSA、普通 RMSD、Binder RMSD、pLDDT、ipTM、min iPAE、热点接触等指标，并交互查看设计/复折叠/叠加结构。
6. **分子对接**：勾选一个或多个候选蛋白，提交原始底物或类似物（SDF/MOL2/SMILES 或 SMILES 文本），AutoDock Vina 执行对接，展示结合能、接触残基、热点命中率及可交互对接构象。
7. **下载结果**：结果页可下载全部结构、指标表、复折叠与对接结果压缩包。

## 目录结构

- `backend/`：FastAPI 接口、分子解析、任务队列、复折叠/指标、分子对接
- `frontend/`：暗色 UI 与 3Dmol 可视化
- `data/uploads/`：上传底物及标准化 CIF/PDB/SDF
- `data/jobs/`：设计任务、日志、生成结构、复折叠结果与打包
- `data/dockings/`：分子对接任务与结果
- `tools/vina`：AutoDock Vina 1.2.5
- `tools/apptainer`：基于 bwrap 的 Apptainer 兼容包装器（用于在无用户命名空间权限环境下运行已解包的 OpenFold3 运行时）

## 运行环境说明

- RFD4-Proteina 与 OpenFold3 复用 `/home/yy/RF4_newdesign` 中的环境与权重。
- OpenFold3 运行时已解包到 `/home/yy/RF4_newdesign/.cache/of3_rootfs`，由 `tools/apptainer` 通过 bwrap 挂载显卡驱动库与权重后执行，避免宿主 AppArmor 限制非特权 userns 导致 Apptainer 启动失败。
- 生成与复折叠任务串行执行，避免 8GB 显存争抢；ONNX/JAX 首次编译需要一定时间。
- 对接使用 AutoDock Vina（AutoDock 家族），本机无需额外 HDOCK 服务。
- 依赖清单见 `requirements-lock.txt`（由当前运行环境导出）。

## 安全与资源边界

- `./start.sh` 默认仅监听回环地址 `127.0.0.1:8765`；如需局域网访问，显式设置 `SELENE_HOST=0.0.0.0`，并自备访问控制（当前应用未内置多用户鉴权）。
- 上传文件默认上限 50 MiB（`SELENE_MAX_UPLOAD_BYTES`），SMILES 上限 10000 字符，生成队列与并发对接任务均有上限。
- 服务启动时会把上次进程遗留的 queued/running 任务标记为 interrupted，避免永久停留在运行中。
- 下载接口每次生成独立临时压缩包，响应完成后清理；导出包不含嵌套的 `.zip` 文件，并附带 `export_manifest.json`。
- 健康检查区分存活（`/api/health/live`）与依赖就绪（`/api/health` 的 `ready` 字段）。

## 回归测试

```bash
cd /home/yy/selene/protein-platform
.venv/bin/python -B -m unittest discover -s tests -v
```

前端交互回归使用 Node/Bun 运行 `tests/frontend_sim.mjs`（由测试套件自动调用）。

## 数据修订记录（2026-12-17）

- 受历史评价错配影响的 3 个任务已按精确源标识重新关联并修正对应文件；原压缩包保留为 `*_results_v1_mismatch.zip`，修订版为 `*_results_v2_revised.zip`，新下载会即时生成修订后的压缩包。
- 所有历史结果的界面埋藏面积（BSA）与综合评分已用修复后的平移不变算法重算。
- 原始源码与数据备份位于 `/home/yy/selene/backup_20261217_1040`。
