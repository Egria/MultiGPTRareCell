# LLM Rare Cell V1

在完整稀疏 scRNA-seq 矩阵上发现稀有群体的成员。程序先冻结多视角聚类、差异表达、singleton 和 outlier 证据，再由一个 Discovery Agent 查询、扩展和修订候选。每个输入 cell_id 在最终 partition 中占一行。科学效果与工程验证的实际结果见 [VALIDATION_REPORT.md](VALIDATION_REPORT.md)。

## Single-agent 基准数据

已有旧版 `data/airway`、`data/cellsius` 等目录时，在仓库根目录安装当前代码后直接导入。下面只转换 CellSIUS 的一个真实 view，可从 GUI「新建任务 → 已导入的数据集与 view」选择。转换和「准备快照」均可离线执行。

```bash
.venv/bin/python -m pip install --no-deps -e .
.venv/bin/rarecell-import --data-root ../data --view V001 cellsius
.venv/bin/rarecell ui --workspace work/tasks --port 8787
```

已有旧评估目录时，在仓库根目录运行 `bash scripts/convert_benchmarks.sh` 即可批量导入 12 个基准的全部已有 view 和匹配的 GT。脚本默认读取 `../data` 与 `../LLMRareCell/benchmark`。新环境先按下节安装依赖。旧数据适配、GT 导入、其余数据集和 Windows 访问 DCC GUI 的步骤见[数据使用说明](SINGLE_AGENT_DATASETS.md)。

## 安装与第一次运行

适用于 Linux CPU 和 Slurm 计算节点。已验证 Python 3.9.25 和 3.12.14。项目在独立目录安装，不接管原有 LLMRareCell 项目。在仓库根目录执行以下命令。虚拟环境名称可自行更改。

```bash
python3.9 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'
rarecell demo --mode core --out work/demo_core --seed 1009
cat work/demo_core/run/usage.json
cat work/demo_core/evaluation/targets.tsv
```

仓库的 `dist/` 保存初版 wheel。使用当前导入器及 GUI 时请按上面命令从 checkout 安装。

core demo 使用真实的稀疏归一化、全基因线性与二阶 sketch、Python igraph Leiden、表达检索和隔离评估。脚本策略先列出候选，再按固定优先级对至多两个初始候选请求全局扩展，并提交通过阈值的提案。命令主动暂停一次，再从 SQLite 恢复。输入含 160 个细胞、96 个基因。Seurat 和 OntoAnno 在该模式明确关闭。每次 demo 使用新的空目录。

```bash
python -m pytest -q
rarecell doctor --config configs/real_provider.yaml
```

doctor 区分本地导入/版本检查和网络调用。上面的 Python 安装足以运行 core demo。真实 A3 还需要 R、固定作者包和已部署模型。R 的私有环境安装命令、精确 commit、R/Seurat 配对和 API 方言见 [THIRD_PARTY.md](THIRD_PARTY.md)。

## A3_routed 候选审查、名字盲搜与外扩

在管理器中选择「从快照发现」和实验臂 `A3_routed`，复用同一份快照与注释。也可以在仓库根目录直接运行，下面的 `task` 指向已有任务。

```bash
run=$(mktemp -d "$task/discovery-routed.XXXXXX")
.venv/bin/rarecell discover --mode A3_routed --policy live \
  --snapshot "$task/snapshot" --annotations "$task/annotations" \
  --config "$task/settings.yaml" --seed-review-batch-size 8 \
  --max-agent-turns 800 --max-new-queries 800 --run "$run"
```

流程先保留每颗 seed，并要求模型结合表达与提名逐颗判断名字是否可信。同一 Cell Ontology 编号下的提名只发起一次全局名字调查。模型在隔离上下文中只收到组织、物种、假设名字、细胞总数、工具说明及本次调查的问答。它可以选基因、查强度分布、比较多个表达边界、找群内富集基因，最后冻结确切成员和 0–100 的 RNA 支持分，也可以弃权。这个分数是模型的证据判断，未经概率校准。

### GapClust 候选与近邻步长证据

`configs/A3_routed.yaml` 同时启用以下两项。任务管理器也可以分别选择「GapClust 稀有群初筛」和「边界与争议细胞的近邻步长证据」。

| 环节 | 开关和输入 | 可检查的结果 |
| --- | --- | --- |
| 新建快照并提名 | `rarecell prepare --gapclust` 或 `prepare.gapclust: true`。本地调用作者的 R 包，`prepare.gapclust_k` 默认 200。 | `manifest.json` 记录成功、实际群数或依赖失败原因。`initial.jsonl` 保存原始成员、锚点、偏度、稳定来源 ID 和至多 10 个全局正向 marker。成员完全相同的 GapClust、Seurat 群共用一个候选 ID；部分重叠的候选各自进入审查。 |
| 候选边界及争议复核 | `rarecell discover --mode A3_routed --routed-gap-evidence` 或 `routed_gap_evidence: true`。只需要快照中的表达矩阵，也能用于已有快照。 | `views` 和 `gap_boundary` 返回多锚点距离跳跃的秩、峰值、内外侧 marker 和一致性。冻结前可修改草案。初始冲突和未认领细胞补查使用排除所有争议细胞后的核心，逐细胞结果进入裁决记录并支持离线回放。 |

带有 GapClust 初筛的快照会把 Seurat HVG 群、GapClust 群和单细胞 seed 一起提交审查。默认由 OntoAnno 根据各候选与其余细胞对比得到的正向 marker 提名，agent 分别判断成员是否成群、名称是否有依据。多细胞候选也有各自的原始成员，可保留精确成员、修改边界或弃权。名字盲搜使用单独的上下文。

边界复核在 L2 归一化的 log 表达空间按距离给细胞排序。每个核心最多取 5 个锚点，对相邻距离差计算局部峰值。至少 2 个且不少于三分之二的锚点在相近的秩支持跳跃时才给出内外侧证据。自动裁决只在生物学判据交给几何、原有几何票恰好平局、两侧步长又明确相反时采用这个方向。初筛和复核共享 RNA 证据来源，不会因同一跳跃重复计票。可用 `--no-gapclust`、`--no-routed-gap-evidence` 分别关闭两项做对照。安装初筛所需的 R 包见 [第三方环境](THIRD_PARTY.md)。

### 候选外扩与归属裁决

缺乏支持或未命名的 seed 各自从自己的成员和多视图检索结果开始外扩。即使 seed 本身身份存疑，已有注释中的具体名字仍可进入盲搜队列。使用双背景的历史注释时，邻居独有的提名也可进入。可选的顶层 YAML 列表 `potential_names` 可以提供额外假设。默认的 `routed_conflict_policy: single` 固定所有谱系提名后统一裁决。有交集且名字可靠的同义群可以合并。两个名字均可靠时，模型先只根据名字、组织和物种提出各类别的表达模块，也可以为具体的竞争类别另外指定判别基因，再根据每对候选的实测值判定争议细胞。至少一侧名字存疑时，直接比较两侧独有成员的表达重心。初次计票仅比较已提名该细胞的候选，依次按胜场、累计几何支持度和稳定 ID 排序。若暂定胜者在该细胞的生物学面板或交叉拟合模块上输了直接对决，则沿这些直接对决追溯挑战者。最终选择不会被循环以外的挑战者击败的候选。多个候选都符合时优先保留符合条件的暂定胜者，其次使用初次计票排序。严格父类继续让位。最终每个被提名的细胞恰有一个谱系归属。状态类提交可叠加于谱系分群，其成员可由 candidate ID 在 `candidate_members.tsv` 中查到。

`seed_routes.jsonl` 保存逐颗分流，`route_jobs.jsonl` 保存提名来源，`route_claims.jsonl` 保存成员规则、支持分及弃权，旧策略的 `route_resolutions.jsonl` 保存逐对裁决。强制单选的细胞级证据和每对投票保存在 `run_summary.json` 的 `forced_choice.artifact_ref` 所指文件。使用 `--routed-conflict-policy legacy` 可复现旧流程。`partition.tsv` 为最终分群。`budget.queries_per_route` 默认 8 次探索性表达查询；冻结成员与多视图检索也计入全局查询预算。复用旧 `settings.yaml` 时，显式指定上述预算可覆盖旧配置的较低上限。

新运行的强制单选分三步完成。

1. 模型根据名字和组织指出严格的父子关系，以及各候选所属的广义谱系。若父类在有可靠子类提名的细胞上胜出，程序移除父类，在其余候选间重新计票。可靠的跨谱系类别使用五折留出估计各表达模块的区分度。每一侧至少有三个训练细胞时，两个最强命中模块的平均对数富集差超过 ln(3) 才覆盖原始投票。
2. 控制器在每个谱系任务已经测过的表达规则中查找同时覆盖核心细胞和未认领细胞的边界。复核卡列出匹配数量、被其他候选提名的数量、示例细胞，以及该次查询中基因在核心和新增成员的高表达数。模型可以接受整组、指定成员或搁置。有多个候选获准补收同一个细胞时，再单独裁决这些争议成员。原始计票与补查均有逐细胞记录。
3. 在有原始计数的快照上，模型可以通过 `{"nb_high":"GENE"}` 查询本数据集带测序深度偏置项的负二项混合高表达成分。没有两成分支持时，该边界返回零个成员。在仅有线性表达量的快照上，可使用共表达或 Otsu 规则。具体基因及判别面板由当前任务提出。

`run_summary.json` 的 `forced_choice` 列出父类让位细胞数、补查选项数、获准新增和新增争议细胞数。新运行将决定保存为 `forced_review_book.json`。下列命令在新目录按已保存的决定回放，无需重新调用模型。

```bash
.venv/bin/rarecell reconcile-routed --run "$run" --snapshot "$task/snapshot" \
  --out "${run}.single"
.venv/bin/rarecell evaluate --run "${run}.single" --gt "$gt" --out "${run}.single.evaluation"
```

要用新归属规则重新评估旧提交，在上述 `reconcile-routed` 命令中加 `--direct-votes`。程序先复现并校验历史归属，再应用同一批直接投票。新目录的 `artifacts/forced_choice.json` 中，`ownership_changes` 列出每个改判细胞及前后归属。

在任务管理器的「完整流程」或「发现」选择 `A3_routed` 后，「争议细胞裁决」可选强制单选（默认）或允许多归属。命令行的新发现任务可指定 `--routed-conflict-policy single` 或 `multiple`。对已提交的运行，在界面选择「离线重做争议裁决」，填写原运行目录和快照即可复用投票。提供 GT 时会自动评估。也可以用命令行回放：

```bash
out="${run}.multiple"
.venv/bin/rarecell reconcile-routed --run "$run" --snapshot "$task/snapshot" \
  --direct-votes --routed-conflict-policy multiple --out "$out" &&
.venv/bin/rarecell evaluate --run "$out" --gt "$gt" --out "${out}.evaluation"
```

多归属沿用单选的主归属，并考虑该细胞实际参加投票的其他候选，包括补查后获准的候选。可靠的严格父类让位于提名该细胞的可靠子类。生物学面板和交叉拟合模块的直接胜负可以排除候选。生物学裁决后仍有竞争者时，若几何重采样投票全部指向一侧，可进一步排除弱侧。普通几何多数票和稳定 ID 平局均保留歧义。每一步都保留没有被外部胜者击败的循环。多归属表示身份仍有歧义。

多归属提交的 `memberships.tsv` 每行是一对细胞和群，`is_primary=1` 标记主归属。`ambiguous_cells.tsv` 每个模糊细胞一行，列出主群、群数、所有群 ID 和对应标签；没有模糊细胞时保留表头。零主归属的候选使用 `vote/G…` 群 ID。未认领细胞保留原有 residual 归属。`partition.tsv` 和 `targets.tsv` 可用于对照单选。多归属的逐目标 F1 另见 `membership_targets.tsv`，其每个群独立计成员，沿用相同的 GT 匹配和可判读细胞口径。ARI 和 NMI 仅在互斥分区上计算。

旧运行请显式提供与原策略对应的 `--review-book review_book.json`。回放校验原任务、谱系成员和模型看到的表达摘要。持有匹配的原始 counts、genes、cells 与 dataset.yaml 时，也可使用 `--dataset` 替代 `--snapshot`。缺少原始 baseline 的导出仍支持提交分群评估。

如果 PR #24 的 `A3_routed` 在生成 `frozen.json` 之前报 `Expansion depth exhausted for this lineage`，更新到包含修复的代码后，在原目录执行 `.venv/bin/rarecell resume --run "$run"`。兼容升级保留已完成的回复与查询，升级前后的代码指纹和完成轮数记在 `run_summary.json` 的 `code_upgrade` 中。等 `jq -e '.submitted == true' "$run/run_summary.json"` 成功后，再评估该次提交。

如果旧版本在 `pair/…` 边界复核报 `routed_action_blocked`，同一条 `resume` 命令也能打开原先标为不可续跑的冻结目录。旧导出留在 `history/`。模型可以一轮提交多个只读查询，再根据测量结果单独裁决。某一对反复返回无效动作时，控制器记录 `defer_to_submission`，继续检查其他候选。其余裁决预算用尽时，剩下的候选对同样交给现有的提交重叠规则。发生回退的提交标为 `provisional`；在 `run_summary.json` 用 `routing.reviews` 和 `routing.deferred_pairs` 分别检查模型裁决数和程序转交数。

## A3_adaptive：由模型选择稀有群成员边界

当一个已测共表达查询同时命中候选核心与未认领细胞时，发现模型的上下文会列出 `unclaimed_evidence`。模型可在修订中引用 `evidence_ids`，用 `candidate_ids` 保留核心，以 `matched_evidence_id` 和 `unclaimed_only: true` 补入确切的未认领命中，也可以维持原边界。

在 GUI「新建任务」的实验臂选择 **A3_adaptive · 模型选择稀有群边界**。已经完成准备和 OntoAnno 注释的任务可以选「从快照发现」，填写旧任务的 `snapshot`、`annotations` 和配置文件，再创建新任务。在 DCC 仓库根目录，命令行与 Slurm 的 `discover` 使用相同参数。例如，将变量指向已有任务，再运行：

```bash
old="$PWD/work/tasks/748f3370e00f46e887876123b1341af6"
.venv/bin/rarecell discover --mode A3_adaptive --policy live \
  --snapshot "$old/snapshot" --annotations "$old/annotations" --config "$old/settings.yaml" \
  --run "$PWD/work/adaptive-01"
```

A3_adaptive 复用 A3 的快照和注释。每次扩展先按已有数值规则给出参考提案，同时保存全体可评分细胞的排名、分数间隙、正向基因和不可评分人数。Discovery Agent 可以读取阈下分数，选择综合分、表达分或仅正向表达分以及该候选自己的阈值；也可以用 k-of-m 共检出规则提出一个精确成员集。重选同一份排序的切点复用原数值证据。暂定群可作为独立分群提交。模型在提交前可预览与大群的争抢，按成员集合做差；提交决策会保存实际认领计数。

稀有度报告提供全局分母和可选的参考候选分母。≤5%、≤1%、≤0.1% 用作调查方向。同一候选只标记能满足的最小丰度档。模型可以单独记录带理由的生物学稀有性判断，包括身份未知的暂定群。选择依赖的共表达、相同 RNA 上的多个视图和同一数值观察的再次读取均应保留其证据来源。

模型第一次为某个种子指定边界时，只要与已选群没有重叠，该成员集就进入工作草案。控制器还会在同一排名上暂存一个可行的较宽边界，展示核心、新增成员、最接近的群外细胞和全体可评分群外细胞的分数，并预览两种方案对整体分配的影响。模型可以选择原边界、放宽、另定阈值或放弃。已有草案的运行停滞后，预算允许时留一轮只做最终决策。如果仍然没有明确提交，控制器以 `partial / stalled_provisional` 暂定提交已选草案。GUI 诊断和逐轮记录会显示提交来源。

A3 仍可用作原数值边界的对照。两个主动版本均修复了单细胞扩展时模型写 `background: "all"` 的情况。各实验臂用新的运行目录。历史运行可以直接查看诊断；运行中或暂停的旧版检查点应使用原代码版本恢复。动作和参数见 [PROTOCOL.md](PROTOCOL.md)。

### 调查轮数与单细胞种子

所有 live 实验臂在轮数预算内预留决策时间。默认 12 轮中，T10 是最后的调查机会，T11 要求提交。如果回复仍要求翻页，执行器会记录拒绝，T12 可以纠正。模型提前提交即可结束。没有明确提交且有已选草案时保存为暂定提交；若收尾后仍没有选择，结果为 `partial / decision_missing`。GUI 会显示收尾触发原因。

A2、A3 和 A3_adaptive 的 live 调查会比较所有单细胞种子的前三个有方向 marker，并报告共享模式、相关种子和提名视图。模型整轮只浏览候选时，控制器可以用一个剩余动作对优先种子做一次真实扩展。全程默认最多补查 3 次，可在 YAML 中设置 `budget.max_seed_followups`，设为 0 可关闭自动扩展。每次补查计入原科学查询预算；模型仍决定哪些成员应当成群。GUI 逐轮详情、完整记录和 `seeds.tsv` 区分初筛、扩展和提交。

## 网页任务管理

从安装了当前仓库的 Python 环境启动控制台。之前安装过初版 wheel 的环境可用 `python -m pip install -e .` 更新。首次尝试可以点「运行离线示例」，这会运行真实的 core demo 并生成可下载的 partition 和评估文件。

```bash
# 在仓库根目录运行。安装过初版的环境先执行 .venv/bin/python -m pip install -e .
.venv/bin/rarecell ui --workspace "$PWD/work/tasks" --port 8787
```

在首页「全局模型」填入部署模型 ID（例如 `gpt-6-luna`）并保存，即可同时设置发现和 OntoAnno 的模型。该值保存在当前项目的 `.rarecell-model`，GUI 和同一 checkout 提交的 Slurm 作业均可读取。清空并保存即可恢复 YAML 中的模型。优先级从高到低为任务表单的分项模型或命令行 `--model`、项目全局模型、YAML 中的模型。GUI 任务在入队时保存解析后的配置，恢复任务使用原运行的配置。

打开终端打印的完整私人链接（含 `#` 后的随机令牌）。页面只绑定本机回环地址。每次启动服务会生成新链接，请只在自己的浏览器使用。选择「新建任务 → 完整发现流程」，填写数据集清单或选择已有快照，再选择 A0–A3。真实任务可在表单中填模型名，或指定含模型名的 YAML 配置；相对路径以启动目录为准。A1/A3 可指定已有注释目录，留空则执行 OntoAnno。提供真值 TSV 时会在发现结束并产生结果后单独评估。凭据从启动服务的环境继承。

任务详情提供当前阶段、日志末尾、最近发现事件、细胞/候选计数及已生成的结果文件。可以取消排队、停止运行、用已有 `checkpoint.json` 恢复发现，也可以单独准备、注释或评估。结果未知的 API 调用只有在恢复表单中主动勾选后才会额外重试。停止正在运行的任务会终止其本地进程组；已发出的模型请求可能仍然计费。

OntoAnno 默认对每个 Seurat HVG 群、singleton seed 以及已启用的 GapClust 群各提交一次全局正向 top 10，以打乱顺序的等权基因集给出一个标签。发现阶段按相同 CL ID 合并种子为候选群，并展示每个基因出现于多少个种子的面板中。已有快照可直接使用。[运行与缓存复用](SINGLETON_ANNOTATION.md)

点击任务名称，再选「查看运行诊断」。打开后「完整 LLM 行为记录」自动汇总所有已保存的 OntoAnno 批次、发现轮次、请求上下文、原始回复、用量、动作、执行回执、失败和最终决策。可用 Ctrl+F 搜索候选 ID（H…），对照「动作索引」和对应轮次检查它是否被调查，再复制全文、下载 TXT 或打印。窗口打开时会检查新记录。离线策略标明策略输出，旧运行按已保存的内容显示。OntoAnno 可复用批次，其实际网络调用次数及未采集的用量仍以原始报告为准。

上方摘要显示准备和注释结果、发现停止原因和待调查种子。下方逐轮表仍支持分页及单独查看请求和回执。评估区按实际评分的冻结分群区分已选候选、回退分群和两者的组合，并列出各目标 F1。

命令行创建的运行也可选择「新建任务 → 查看已有运行（只读）」，填写含 `checkpoint.json` 的运行目录。该入口直接读取已有记录，无需重新提交任务或调用模型。如果同级 `evaluation/metrics.json` 的冻结文件哈希与该运行一致，也会显示其评估。缺少 `state.sqlite` 时仍可查看已保存的阶段摘要，模型原文与回执需要原状态库。

每个工作目录有一个串行队列。队列、阶段日志和各任务输出保存在 `--workspace` 下；请选择私有、持久并支持 POSIX 文件锁的目录。关掉浏览器后，执行器继续运行。节点或作业被回收时，重新在相同目录启动服务可恢复排队项；失去执行进程的在途任务标为「已中断」，可手动从发现检查点续跑。恢复沿用原运行目录，结果链接展示该目录当前发布的文件。独立的准备和注释阶段可在详情所示的任务目录中找到产物。

**在 Duke DCC 使用。** 可以在本机按 Duke 的 Remote SSH 指南配置 `dcc-cpu` 别名，再从 Windows PowerShell 打开下列连接。进入该 SSH 会话后，在分配到的计算节点启动上述控制台，并在本机浏览器打开它打印的链接。若使用已经连接到该计算节点的 VS Code，也可在 Ports 面板转发 8787。队列内的任务共享当前 Slurm allocation 的资源和时限。[Duke Remote SSH 配置](https://oit-rc.pages.oit.duke.edu/rcsupportdocs/dcc/vscode/)

```powershell
ssh -L 8787:127.0.0.1:8787 dcc-cpu
```

**更新 GUI 和复用现有 SSH 转发。** 首次从旧版切换时，保持本机运行 SSH 转发的窗口打开。在 DCC 的同一节点停止旧 GUI 进程，在仓库内执行：

```bash
git pull --ff-only
.venv/bin/python -m pip install --no-deps -e .
.venv/bin/rarecell ui --workspace "$PWD/work/tasks" --port 8787
```

在原浏览器标签打开这一次打印的私人链接。以后在同一 checkout 更新所在分支（例如 `git pull --ff-only`）即可。启动器监测已安装包的 Python 模块和网页资源，通过同一监听端口切换 GUI；浏览器保留登录，自动刷新并重新打开当前任务。正在填写任务或修改全局模型时会延后刷新。旧进程处理完在途请求后退出，队列执行器继续处理已领取的任务。新版 GUI 启动失败时旧版继续服务，修正文件后会再次尝试。需要更新 Python/R 依赖时按该版本说明单独安装。

SSH 转发由本机 SSH 会话持有。更新 GUI 时保持该会话、DCC 节点和端口不变，即可复用原来的转发。若在同一个交互式 SSH 窗口前台启动 GUI，Ctrl+C 返回远端 shell 后可直接重新启动；若连接命令直接执行 GUI 并随它退出，可为首次迁移单独使用持续的端口转发会话。节点被回收或 SSH 本身断开后需要重新连接。

### DCC 的 R 环境、密钥与批处理

在 DCC 登录或计算节点从 checkout 运行 `rarecell` 时，启动器自动执行 `module load R/4.3.1-rhel8`，并将 `R_LIBS_USER` 指向仓库同级的 `r-libs/MultiGPTRareCell/4.3.1-rhel8`。其他安装位置可用 `RARECELL_R_MODULE` 和 `RARECELL_R_LIBS_USER` 指定；将前者设为空字符串可使用自己已加载的 R 环境。在其他主机默认沿用当前 R 环境。

将已有的 `.api_keys` 放在仓库根目录，每行使用 `NAME=value` 或 `export NAME="value"`。支持引号、空行和注释，值按字面量读取。官方 OpenAI 接口默认使用 `OPENAI_API_KEY`。文件中的凭据覆盖同名凭据环境变量。启动器保留模块设置的 PATH、动态库路径和 R 库路径。DCC 上的 doctor、GUI 工作进程与批处理使用模块解析出的同一个 Rscript；显式填写的 prepare.rscript 或 annotation.rscript 优先。用 `rarecell doctor --config real.yaml` 查看两个组件各自的 `rscript` 字段。密钥由启动进程传给子进程。更新密钥后重新启动 GUI，新提交的批处理作业会在计算节点重新读取文件。可以用 `chmod 600 .api_keys` 限制文件访问。

在仓库根目录执行以下命令。网页与命令行均可设置同一份全局模型。

```bash
.venv/bin/rarecell model --set gpt-6-luna
.venv/bin/rarecell doctor --config real.yaml
sbatch --time=00:10:00 scripts/rarecell.sbatch doctor --config real.yaml
sbatch --time=02:00:00 --cpus-per-task=4 --mem=16G scripts/rarecell.sbatch \
  discover --snapshot work/prepared --annotations work/annotations --run work/A3 --mode A3 --config real.yaml
```

资源、账号和 partition 参数放在脚本名之前。批处理入口使用提交目录中的 `.venv` 和 `.api_keys`，按作业启动时的全局模型运行。要在提交时指定模型，可在子命令后加 `--model gpt-6-luna`。脚本默认使用 Slurm 的 `--export=NIL`，自定义模块和库目录可在自己的作业脚本里设置。GUI 队列在它所在的 allocation 内串行运行。

## 输入

| 文件 | 契约 |
|---|---|
| counts.npz | SciPy CSR，cells × genes。每一项有限且非负。 |
| cells.tsv | 必需 cell_id，唯一且稳定。可含原始 barcode、sample_id、batch 等允许字段。 |
| genes.tsv | 必需 gene_id，可选 symbol、species。用稳定 ID 解决重复 symbol。 |
| dataset.yaml | 四个输入字段组如下。路径相对此文件。 |

```yaml
counts: counts.npz
cells: cells.tsv
genes: genes.tsv
orientation: cells_by_genes
layer: counts
species: human
tissue: peripheral blood
allowed_metadata: [sample_id, batch]
```

示例要求 cells.tsv 确实含有 sample_id 和 batch；没有这些列时用空列表。每一行和每一列分别对齐原始细胞表和基因表。没有额外过滤步骤。counts 在本地按库大小缩放后取 log1p。已有的同类表达层应声明为 log1p_normalized，仍通过 counts 字段指定 NPZ；此时没有可还原的原始 counts，Seurat VST 会记录其输入限制。全零行保留。GT 存在发现目录之外，示例格式为含 cell_id、label 的两列 TSV。评估器要求完整覆盖，缺失的 VDJ 判读需在实验设计中先处理。

examples/minimal_sparse/input 是可读的最小文件实例。examples/datasets 提供 PBMC-TCR、Villani、PGC、Baron、CellSIUS/spheroid 和 GSE156490 入口。MAIT 144/72/36/18/9 的净化输入生成方式见 [DOC_EVALUATION.md](DOC_EVALUATION.md)。

## 真实准备与模型配置

复制配置文件，在全局模型或两个模型字段中填写实际部署的模型名。provider 控制主 Agent，annotation 控制作者的注释模块。密钥通过对应环境变量提供。自定义兼容接口须按服务配置 base_url、endpoint 和 api_style。脚本不假定模型支持 temperature、seed 或固定 token 上限。应在集群作业环境继承凭据和私有 R 库。

```bash
cp configs/real_provider.yaml real.yaml
# 若两个组件使用不同模型，可清空全局模型后分别设置 provider.model 与 annotation.model。
rarecell doctor --config real.yaml
rarecell prepare --dataset data/pbmc_tcr/dataset.yaml --out work/prepared --config real.yaml
rarecell annotate --snapshot work/prepared --out work/annotations --config real.yaml
rarecell discover --snapshot work/prepared --annotations work/annotations \
  --run work/A3 --cache work/query_cache --mode A3 --config real.yaml
rarecell resume --run work/A3
rarecell evaluate --run work/A3 --gt fixtures/pbmc_tcr/gt.tsv --out work/evaluation/A3
```

实验性二阶分支可在 real.yaml 的 prepare.views 中增加 V_TENSOR2，或在 prepare 命令单独使用 configs/tensor2.yaml。不同表示各建一张图。正式比较需要各臂指向同一个 prepare snapshot；发现参数不会反向修改该 snapshot。输入为 counts 时，快照保存 raw.npz 和 data.npz。每种方法的已用参数、依赖、阶段状态和数据哈希记在 manifest.json。线性、二阶与 Gini 的数值定义及边界见 [ALGORITHMS.md](ALGORITHMS.md)。

在依赖已配置的环境测试整个 A3 接口，可运行真实 integration demo。低能力模型可能给出无法配对的注释或无法解析的动作；此时会导出 partial 及其原因。合成输入的基因使用匿名标识，注释可为 unknown。

```bash
rarecell demo --mode integration --out work/demo_live --config real.yaml
```

## 消融与固定策略对照

| 实验臂 | OntoAnno 建议 | 新增数值查询 | 决策策略 |
|---|---|---|---|
| A0 | 关闭 | 禁止 | 真实主 Agent |
| A1 | 开启 | 禁止 | 真实主 Agent |
| A2 | 关闭 | 允许 | 真实主 Agent |
| A3 | 开启 | 允许 | 真实主 Agent |
| fixed | 与 A3 同源 | 与 A3 相同的上限 | 预定优先级 |

```bash
rarecell ablate --snapshot work/prepared --annotations work/annotations \
  --out work/comparison --arms A0 A1 A2 A3 fixed --config real.yaml
rarecell evaluate --run work/comparison/fixed --gt fixtures/pbmc_tcr/gt.tsv \
  --out work/evaluation/fixed
```

每臂创建独立数据库、队列、证据和决定。可预先运行 annotate 一次；省略 ablate 的 --annotations 时会在比较目录中生成共用注释。A0/A2 不加载标签。A0/A1 的 finalizer 仅用预计算成员和确定性回退。每臂对同一合法科学请求首次提出时都扣逻辑预算，真实计算次数和跨臂缓存命中另计。各个已成功视角的两个预定分辨率都有完整的确定性 partition 和单独的评估记录。

固定对照按 outlier 来源优先、其余单例其次、其他候选最后的顺序处理；同层优先小候选，然后用稳定成员 ID、候选 ID 排序。只对初始候选执行一次同规则扩展，按配置分批。提交所有有新增成员的扩展；多个候选争用同一细胞时沿用下述未决规则。此策略和 A3 共用新增查询上限，报告各自实际查询量，可进一步按相同实耗比较。

## 调查、预算和恢复

每次模型调用使用重新组装的完整契约、当前状态摘要、近期工具回执和剩余预算。模型只看到工具名和已登记的实体。科学计算读取本地稀疏矩阵，较长的细胞列表和数值只能分页获取。首次科学请求默认最多 25 个，最多 18 个常规模型回合，每轮至多 12 个动作，每条谱系默认仅一轮扩展。连续三个无进展回合结束。context_bytes 控制序列化上下文的字节预算。可设 max_reported_tokens 为正整数，收到的累计 token 用量达此值时停止下一次调用；单次回复有可能跨过该值。启用此预算且服务未报告总用量时停止。数值 0 关闭累计 token 检查。精确的扩展阈值和空背景处理见 [ALGORITHMS.md](ALGORITHMS.md)。

```bash
rarecell discover --snapshot work/prepared --mode A2 --config real.yaml \
  --run work/paused --cache work/query_cache --pause-after 2
rarecell resume --run work/paused
```

暂停导出的 frozen.json 及其文件在恢复时保存于 history，原先已评分的部分分配仍可复核。正常提交后重复 resume 只核验并读取冻结结果。中断的本地计算会检查已发布产物并恢复；同一组的成员编辑事务要么全部提交，要么全部回滚。网络断开时远端可能已执行。检查服务记录后，可用 resume --run work/paused --retry-unknown 明确发起一次额外尝试。改变发现模型、方法或冻结输入时使用新的运行目录。若 A1/A3 因注释阻塞，可在原先指定的注释目录完成 annotate，然后 resume。收到格式错误时查 events.jsonl 和 SQLite 中的 Receipt，以确定哪个请求需要澄清。

如果 `A3_routed` 的摘要是 `routed_query_budget` 或 `routed_turn_budget` 且 `submitted=false`，可以在原目录提高累计上限。下面的 4,000 包含已用额度。

```bash
rarecell resume --run "$run" --max-new-queries 4000 --max-agent-turns 4000 --routed-workers 4
```

控制器从 SQLite 中恢复已付费的回复、已完成的查询和冻结的候选。原始配置继续保存在 `config_resolved.yaml`，每次批准的新上限写入 `run_summary.json` 的 `budget_extensions`，旧评估对应的冻结文件保存在 `history/`。使用任务管理器时，在“恢复发现”中填入新的查询和轮次总上限。

`--routed-workers` 控制一个 A3_routed 作业内最多同时发出的发现模型请求。新运行默认 1，可在 `discover` 或 `resume` 时指定 1–16。每个 seed 或名字使用独立上下文，同一候选的下一轮会等待上一轮测量。SQLite 写入、本地表达查询和最终提交由一个控制器负责。并发任务共享原来的模型、累计查询和轮次上限。启用累计 token 硬上限 `max_reported_tokens` 时，控制器逐次核算用量后再发送下一条请求。

可以从 4 个 worker 开始，按项目的每分钟请求数、每分钟 token 数和实际限流情况调整。临时限流的并发请求共享冷却时间并进行有限次数的退避重试。每个 worker 仍使用配置中的发现模型。组织和项目对同一模型的请求共享额度。[OpenAI 速率限制](https://developers.openai.com/api/docs/guides/rate-limits/)

## 产物与解释

| 路径 | 内容 |
|---|---|
| config_resolved.yaml、project_contract.yaml、manifest.json | 冻结的配置、17 条项目契约和 prepare 清单 |
| state.sqlite、events.jsonl、checkpoint.json | 持久科学状态、有序事件、恢复所需引用 |
| artifacts/ | 注册的数值结果、基线与可验证的内容哈希 |
| candidates.jsonl、candidate_members.tsv | 初始候选与修订、父谱系和真实成员 |
| seeds.tsv、candidate_tasks.tsv | 每个独立 seed、原始 barcode、调查状态、最终去向及全部初始候选的待查清单 |
| annotations.tsv、evidence.jsonl、decisions.jsonl | 注释及其来源、证据卡和依据 |
| partition.tsv、groups.tsv、conflicts.jsonl | 一行一个 cell_id、实际群组的成员哈希、冲突处置 |
| usage.json、run_summary.json、frozen.json | 成本与预算、实际完成状态、冻结文件 SHA-256 |
| 单独的 evaluation 目录 | 匹配的目标 P/R/F1、ARI/NMI、最佳单候选诊断、新成员与碎片统计 |

一个细胞被恰好一个提交候选认领时沿用其标签及状态。零认领或多认领时，标记 unresolved 并保留同一预计算粗群的剩余成员；存在多个粗类配方时依次优先 V_HVG、V_LINEAR、V_GINI、V_TENSOR2，并选最小分辨率。没有基线时，每个此类细胞保留独立未决 ID。partition 中的 claim 组只含无争议成员，groups.tsv 按实际分配重新计算版本，候选的原始成员版本仍可审计。此回退可提高全局 ARI，而目标稀有群 F1 仍可能为零。

评价首先对提交群体和全部 GT 类别做全局一对一最大总 F1 匹配。最佳单候选 F1 是冻结后的另一项离线诊断。不能将二者混用。真实数据部署、重复实验与完整标签要求见 [DOC_EVALUATION.md](DOC_EVALUATION.md)。

## 常见故障

- **Seurat marker 阶段失败。** 使用 Seurat 5.3.0 与 SeuratObject 5.2.0 的配对；固定环境和命令见 THIRD_PARTY.md。查看 manifest 的 stages，修正依赖后生成一个新 snapshot。
- **A3 无法启动。** 查看 annotation_status.json 中的错误、分组数和上游凭据环境变量。明确选择 A2 会新建无标签实验臂；原 A3 保留实际状态。
- **大输入或 Slurm 作业超时。** 按 cells × sketch_dim、HVG 缩放、KNN 和每次全细胞扫描分配内存与时间。scale_max_bytes 约束 Seurat 选定特征层。大样本高维精确近邻可能耗时，尚未发布生产吞吐保证。所有节点能访问同一 snapshot、运行目录和缓存时，可在下一个作业中恢复。底层文件系统需支持 POSIX 文件锁、原子 rename 和 SQLite。
- **退出码 2。** 查看标准错误或 JSON 中的 status/detail。处于 partial 的 discovery 仍可能已有覆盖全部细胞的 partition。评估结果应与 run_summary 一起读取。
- **重复运行输出目录已存在。** prepare 和 ablate 要求新的目标目录。恢复用 resume。重新评分时可复用内容相同的目录；不同冻结版本或 GT 用不同评价目录。

软协议和精确身份边界见 [PROTOCOL.md](PROTOCOL.md)，状态与证据依赖见 [DOC_STATE.md](DOC_STATE.md)，实现和测试索引见 [REQUIREMENTS_TRACEABILITY.md](REQUIREMENTS_TRACEABILITY.md)。

## 复现公开 PBMC 接口测试

SeuratObject 自带的 pbmc_small 可以单独导出原始 RNA counts 和 ID。该示例不导出对象元数据中的分群结果。使用下列命令可以复现输入；具体的真实调用配置与测得状态见 VALIDATION_REPORT.md。

```bash
python examples/export_pbmc_small.py --out work/pbmc_small_input
rarecell prepare --dataset work/pbmc_small_input/dataset.yaml --out work/pbmc_small_snapshot --config real.yaml
```

标记为 partial 的注释批次也可保留经校验的成功行。此时 A1/A3 只使用真实返回并匹配成功的建议，其结果保留 partial。没有一行可用时，将冻结完整未决分配并报告 annotation_blocked。新注释版本若已改变此前看到的证据，请新建实验臂。可以通过 discover 的 --replication-id 或 ablate 的 --replication-prefix 显式绑定预登记重复；未指明的独立运行仅有 run_id。
