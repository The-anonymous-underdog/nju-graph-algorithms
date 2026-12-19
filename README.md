# 南京大学问题求解 OJ 大作业 · 面向对象图算法库

本项目用 Python 实现图算法库，包含 **68 个命令入口**，覆盖教材所有章节伪代码对应的算法和一些竞赛常用和特殊情况的拓充算法。算法可从命令行接收 JSON 用例，也可以直接从 Python 导入对象和方法。

## 1. 克隆与自检

环境要求为 **Python 3.11 或以上**。直接运行时只用 Python 标准库，无第三方依赖。

```sh
git clone https://github.com/The-anonymous-underdog/nju-graph-algorithms.git
cd nju-graph-algorithms
python run.py check
python run.py list --numbered
```

在只提供 `python3` 的环境里，可用 `python3 run.py`。在仓库根目录也可以用以下平台脚本。两个脚本均接受 `check`、`list`、`example`、`run`，并支持用环境变量 `PYTHON` 指定解释器。

| 平台 | 自检命令 |
| --- | --- |
| Windows PowerShell | `.\run.ps1 check` |
| Linux、macOS 或 Git Bash | `sh ./run.sh check` |
| 通用 Python 入口 | `python run.py check` |

自检会运行 68 个基本样例和 22 个变体样例，逐一比较实际输出或预期错误。成功后显示以下两行。

```text
PASS 68 algorithm examples
PASS 22 additional variant examples
```

## 2. 怎样运行自己的用例

| 操作 | 命令 |
| --- | --- |
| 查看编号和命令名 | `python run.py list --numbered` |
| 只获取算法命令名，每行一项 | `python run.py list` |
| 查看 Dijkstra 的样例输入 | `python run.py example dijkstra` 或 `python run.py example 18` |
| 用文件里的 JSON 运行单个算法 | `python run.py run dijkstra case.json` |
| 从标准输入读取 JSON | `python run.py run dijkstra -` |
| 把自带样例直接交给算法 | `python run.py example dijkstra \| python run.py run dijkstra -` |

`run` 和 `example` 都接受命令名或编号。自动化脚本可使用命令名。每次 `run` 读取一个 JSON 对象，向标准输出写一行 JSON。文件使用 UTF-8，允许带 BOM。省略文件名时也从标准输入读。诊断信息写入标准错误。退出码 `0` 表示成功，`1` 表示自检结果不匹配，`2` 表示命令、输入或运行参数有误。

例如，将下面的内容保存成 `case.json`，然后执行 `python run.py run dijkstra case.json`。

```json
{"n":4,"directed":true,"edges":[[0,1,2],[0,2,4],[1,2,1],[2,3,3],[1,3,8]],"source":0,"target":3}
```

```json
{"distance":[0,2,3,6],"parent":[null,0,1,2],"parent_edge":[null,0,2,3],"path":{"vertices":[0,1,2,3],"edges":[0,2,3]}}
```

从 `0` 出发到 `3` 的最短路是 `0→1→2→3`，总权为 `2+1+3=6`。`path.edges` 是原输入边编号，按输入顺序从 `0` 开始。所有内置用例的 `input`、`expected` 和 `variants` 见 [样例文件](graphlib_oj/examples.json)。预期报错的变体使用 `error` 字段。

### 通用输入与验收规则

- 普通图使用 `n`、`edges` 和可选的 `directed`。顶点编号为 `0` 到 `n-1`，默认无向。边可以写成 `[u,v]` 或 `[u,v,w]`，省略边权时取 `1`。平行边有各自的边编号。
- 单源加权最短路返回 `distance`、`parent`、`parent_edge`。提供 `target` 时会增加 `path`。BFS 的 `path` 是顶点列表。JSON 中不可达距离为 `null`。
- 某些可行性问题用 `null` 表示无解，例如欧拉迹、二分图染色或完美匹配。输入格式错误、图类型不符、算法要求禁止的负环等会报错。各命令的前提见后面的参数表。
- 同一个问题可能有多组正确答案。这种情况下，可以按最短距离、匹配大小、流量或总权比对目标值，再验证返回路径、配对或流量是否合法。
- 二分图左右部各自从 `0` 编号。`2sat` 的文字采用带符号的 **1 基编号**，例如 `-2` 表示变量 2 的否定。

## 3. 代码中的面向对象设计

图和求解器分别由对象持有。`Graph` 管理顶点、邻接表和边编号，其他类通过 `neighbors(u)`、`arcs()` 等方法读取图。把同一个图对象交给 `Traversal` 或 `ShortestPaths`，就能在同一份数据上查询遍历或最短距离。

| 源文件 | 类与职责 |
| --- | --- |
| [model.py](graphlib_oj/model.py) | `Graph`、`Edge` 封装图与边。`GraphPair` 和 `DisjointSet` 各自保存图状态或集合状态 |
| [traversal.py](graphlib_oj/traversal.py) | `Traversal` 提供遍历、可达性和染色。`Connectivity` 继承 `Traversal`，复用搜索逻辑，增加割点、桥和强连通分量。`TwoSAT` 管理蕴含图 |
| [paths.py](graphlib_oj/paths.py)、[trees.py](graphlib_oj/trees.py) | `ShortestPaths` 接收图，返回能还原路径的 `PathResult`。`SpanningTrees` 提供 Prim、Kruskal 等方法，`TreeIndex` 保存树上查询的倍增表 |
| [flow.py](graphlib_oj/flow.py) | `FlowNetwork` 保存边的容量和费用，每次求解建立一份新的残量图。同一个网络对象可以先跑 Ford–Fulkerson，再跑 Dinic，得到各自的 `FlowResult` |
| [matching.py](graphlib_oj/matching.py)、[weighted_blossom.py](graphlib_oj/weighted_blossom.py) | `BipartiteGraph`、`GeneralMatching`、`Assignment` 分别负责二分图匹配、一般图匹配和带权指派 |
| [tours.py](graphlib_oj/tours.py) | `Euler`、`Postman`、`MixedPostman`、`TravelingSalesman` 管理路线问题。邮递员和 Christofides 方法会调用最短路、匹配或网络流等已有对象 |
| [structure.py](graphlib_oj/structure.py)、[lr_planarity.py](graphlib_oj/lr_planarity.py) | `GraphSets`、`Coloring`、`Planarity` 分别提供顶点与边的集合算法、染色和平面性判定 |
| [cli.py](graphlib_oj/cli.py) | 将 JSON 输入转换为对象，调用相应方法，再输出 JSON。Python 代码可以直接导入同一套类 |

在仓库根目录打开 Python 即可调用下面的接口。两种最大流算法复用同一个网络对象。

```python
from graphlib_oj import FlowNetwork,Graph,ShortestPaths,Traversal

graph=Graph(4,[(0,1,2),(0,2,4),(1,2,1),(2,3,3)],directed=True)
print(Traversal(graph).bfs(0).distance[3])
result=ShortestPaths(graph).dijkstra(0)
print(result.distance[3])
print(result.path_to(3)['vertices'])

network=FlowNetwork(3)
network.add_edge(0,1,3)
network.add_edge(1,2,2)
print(network.ford_fulkerson(0,2).value)
print(network.dinic(0,2).value)
```

```text
2
6
[0, 1, 2, 3]
2
2
```

第一行是 BFS 求得的最少边数，第二行是 Dijkstra 求得的最小边权和。`Graph.add_edge(u,v,w)` 返回新边编号。修改树后需要重新建立 `TreeIndex`。

## 4. 教材各章与算法编号

**01–47** 为教材内容，按学习顺序排列。**48–68** 是扩展部分。表中每组命令按编号顺序列出。

| 教材章节 | 授课周 | 编号 | 算法与命令 |
| --- | --- | --- | --- |
| 《图论与算法》第 1 章 图的基本概念 | 3-1 | 01 | 图的补、交、并、差和对称差 `graph-ops` |
| 第 2 章 连通和遍历 | 3-2 | 02–06 | 深度优先搜索 `dfs`、连通分量 `components`、双连通与割点桥 `lowlink`、割点桥与 DFS 时间戳 `dfscv`、广度优先搜索 `bfs` |
| 第 3 章 圈和遍历 | 3-3 | 07–09 | BFS 二分图染色 `bipartite`、DFS 二分图染色 `bipartite-coloring`、Hierholzer 欧拉迹 `euler` |
| 第 4 章 连通度 | 3-4 | 10–11 | 点连通度 `vertex-connectivity`、边连通度 `edge-connectivity`。点双块也可用 04 查看 |
| 第 5 章 匹配 | 3-5 | 12–14 | 教材无权匈牙利增广法 `kuhn`、Hopcroft–Karp `hopcroft-karp`、一般图缩花匹配 `blossom` |
| 第 6 章 赋权图 §6.1 和《算法导论》第 24 章 | 3-6 | 15–19 | `bellman-ford`、拓扑排序 `toposort`、有向无环图最短路 `dag-shortest`、`dijkstra`、差分约束 `difference-constraints` |
| 《算法导论》第 25 章及习题 25-2 | 3-7 | 20–26 | 最小加法矩阵 `min-plus-apsp`、`floyd-warshall`、Floyd 路径还原 `floyd-path`、传递闭包 `closure`、`johnson`、d 叉堆单源与全源最短路 `dary-dijkstra`、`dary-all-pairs` |
| 第 6 章 赋权图 §6.2–6.3 | 3-8 | 27–29 | `prim`、`kruskal`、无向中国邮递员 `postman-undirected` |
| 第 6 章 赋权图 §6.4 作业 | 3-9 | 30–31 | 旅行商最近邻 `tsp-nearest`、Christofides 近似 `christofides` |
| 第 7 章 有向图 §7.1–7.4 | 3-9 | 32–33 | 强连通定向 `strong-orientation`、强连通分量 `scc` |
| 第 7 章 有向图 §7.5 | 3-10 | 34 | Ford–Fulkerson 最大流 `ford-fulkerson` |
| 第 8 章 独立、覆盖和支配 | 3-11 | 35–43 | 极大匹配 `maximal-matching`、一般图最小边覆盖 `minimum-edge-cover`、边支配 `edge-dominating-set`、二分图最小边覆盖 `bipartite-edge-cover`、二分图最小点覆盖 `bipartite-cover`、二分图最大独立集 `bipartite-independent`、点覆盖 2 近似 `vertex-cover-2approx`、贪心独立集 `greedy-independent`、教材贪心支配集 `dominating-set-textbook` |
| 第 9 章 染色 | 3-12 | 44–46 | Misra–Gries 边染色 `misra-gries`、二分图分治边染色 `dcec`、贪心点染色 `vertex-coloring` |
| 第 10 章 平面 | 3-13 | 47 | DMP 平面性判定 `planarity-dmp` |

### 扩展编号

| 编号 | 算法与命令 |
| --- | --- |
| 48–54 | 动态双图 `graph-pair`、等距子图检验 `isometric`、并查集 `disjoint-set`、最近公共祖先和树上最大边权 `tree-queries`、瓶颈路 `mst-bottleneck`、次小生成树 `second-mst`、`2sat` |
| 55–62 | 0–1 BFS `zero-one-bfs`、桶最短路 `dial`、带权匈牙利指派 `hungarian`、最小权完美匹配 `weighted-perfect-matching`、最大流 `edmonds-karp`、`dinic`、最小费用流 `min-cost-flow`、贪心支配 `dominating-set-greedy` |
| 63–68 | 二分图交错链边染色 `bipartite-edge-coloring`、Left–Right 平面判定 `planarity-lr`、双树旅行商 `tsp-double-tree`、精确旅行商 `held-karp`、有向邮递员 `postman-directed`、混合图邮递员 `postman-mixed` |

## 5. 命令参数速查

下面列出普通图字段之外的常用参数。各命令均可用 `python run.py example 命令名` 获取一份完整输入。

| 命令 | 常用参数与结果 |
| --- | --- |
| `graph-ops` | `operation` 取 `complement`、`union`、`intersection`、`difference` 或 `symmetric-difference`。涉及第二张图时给 `other_edges`。按简单图处理 |
| `dfs`、`bfs`、`components` | DFS 可给 `source`，返回访问和退出顺序。BFS 给 `sources`，可以是单个点或点列表，可加 `target`。有向图的弱连通分量用 `weak:true` |
| `lowlink`、`dfscv`、`strong-orientation` | 用无向图。`dfscv` 返回割点、桥的边编号及从 1 开始的 `dfn`、`low`。`lowlink` 还返回点双块和边双分量，可设 `include_dfs_orientation:true` 查看每条边的 DFS 定向。强连通定向无解时为 `null` |
| `bipartite`、`bipartite-coloring`、`euler` | 前两项给无向图做 0/1 染色，分别默认 BFS 和 DFS，奇环或自环返回 `null`。`euler` 支持有向和无向图，可给 `start` 或设 `circuit:true`，返回顶点、边编号和总权 |
| `vertex-connectivity`、`edge-connectivity` | 无向图。分别使用拆点最大流和 Stoer–Wagner 收缩。边连通度逐条计入平行边 |
| `kuhn`、`hopcroft-karp`、`bipartite-cover`、`bipartite-independent`、`bipartite-edge-cover` | 输入 `left`、`right` 两部点数和 `edges:[[u,v],...]`。两种匹配返回 `size` 和 `pairs`。二分图有孤立点时最小边覆盖返回 `null` |
| `blossom`、`minimum-edge-cover`、`weighted-perfect-matching` | 一般无向图。依次求最大基数匹配、最小边覆盖和最小权完美匹配。完美匹配至多 16 点用状态压缩，更大时用带权缩花。无完美匹配返回 `null` |
| `hungarian` | `matrix` 为 `n×m` 的完整费用矩阵，`n≤m`。默认最小化，也可设 `maximum:true` |
| `bellman-ford`、`dag-shortest`、`dijkstra`、`dary-dijkstra`、`zero-one-bfs`、`dial` | 通用输入加 `source`，可给 `target`。Bellman–Ford 和有向无环图最短路允许负边。Dijkstra 要求非负权，可设 `mode` 为 `heap`、`dense` 或 `dary`。d 叉堆可给 `arity`。0–1 BFS 仅用权值 0、1。Dial 用小非负整数权，可指定 `max_weight` |
| `difference-constraints` | `constraints:[[u,v,bound],...]` 表示 `x[v]−x[u]≤bound`。返回可行赋值或 `null` |
| `min-plus-apsp`、`floyd-warshall`、`floyd-path`、`johnson`、`dary-all-pairs` | 全源最短路。Floyd 返回 `distance` 和 `next`。路径还原给 `source`、`target` 或批量的 `queries:[[u,v],...]`，可设 `method:"recursive"`。`dary-all-pairs` 默认非负权，设 `reweight:true` 后可处理负边。全源最短路遇负环时报错 |
| `toposort`、`scc`、`closure` | 拓扑排序用 `method:"kahn"` 或 `"dfs"`，有环时报错。强连通分量用 `"tarjan"` 或 `"kosaraju"`。可达性用 `bfs`、`dfs`、`warshall`、`dag` 或 `scc`，可给 `queries` 查询点对，点可达自身 |
| `prim`、`kruskal` | 默认求最小生成森林，可设 `maximum:true`。Prim 可设 `dense:true` 或 `matrix:true`。Kruskal 的 `buckets:true` 用于小非负整数权。返回总权、边编号和分量数 |
| `tree-queries`、`mst-bottleneck`、`second-mst` | 树上查询给 `queries` 和可选的 `root`。瓶颈路给 `u`、`v`。次小生成树可设 `strict:true`，只接受权重严格大于最小生成树的方案 |
| `ford-fulkerson`、`edmonds-karp`、`dinic` | 输入 `n,s,t` 和 `edges:[[u,v,capacity],...]`。返回最大流 `value`、逐边流量 `edge_flow` 和最小割源侧 `source_side` |
| `min-cost-flow` | 容量边改用 `[u,v,capacity,cost]`。`limit` 为流量上限，省略或为 `-1` 时不限。默认把有限容量负费用环上的循环流计入全局最优费用。`cycle_scope:"reject"` 遇负费用环时报错，`"reachable"` 只检查源点可达的负费用环，并按源点增广计算费用 |
| `maximal-matching`、`edge-dominating-set`、`vertex-cover-2approx`、`greedy-independent`、`dominating-set-textbook`、`dominating-set-greedy` | 极大匹配和边支配返回边编号，其余返回顶点列表。教材支配集法按剩余度选点，扩展贪心法按新增覆盖量选点 |
| `misra-gries`、`dcec`、`vertex-coloring`、`bipartite-edge-coloring` | 依次为简单无向图的至多 `Δ+1` 边染色、二分无向图的 `Δ` 边染色、贪心点染色、左右部分开提供的二分图边染色。`Δ` 是最大度。最后一项合并重边并返回实际染色的边表 |
| `planarity-dmp`、`planarity-lr` | 返回布尔值，按底层简单无向图判断平面性 |
| `tsp-nearest`、`christofides`、`tsp-double-tree`、`held-karp` | `matrix` 为完整非负距离矩阵，对角线为 0，可给 `start`。最近邻与 Held–Karp 支持非对称距离。对称时最近邻可选 `two_opt:true`。Christofides 和双树要求对称且满足三角不等式，近似比为 `3/2` 和 `2`。Held–Karp 精确求解，限 18 点 |
| `postman-undirected`、`postman-directed`、`postman-mixed` | 求覆盖每条边至少一次的最短闭合路线，返回顶点、边编号和总权。使用非负权，有向和混合版要求整数权。混合图的边为 `[u,v,w,directed]`，精确求解限 14 条非自环无向边 |
| `graph-pair`、`isometric` | 动态双图的 `edges` 并列给出 `[side,u,v]`，`operations` 用 `["toggle",side,u,v]`、`["complement",side]` 或 `["counts"]`，`side` 为 0 或 1。等距子图给 `vertices`，检查保留点之间的无权距离 |
| `disjoint-set`、`2sat` | 并查集可给初始边、`operations` 和 `queries`。操作 `[0,u,v]` 合并，`[1,u,v]` 查询是否同集合。`2sat` 给 `clauses:[[a,b],...]`，矛盾时返回 `null` |
