# 图论与算法 · 面向对象算法库

南京大学图论与算法课程 OJ 大作业。使用 Python 3.11 或以上版本和标准库。可通过命令行读取 JSON 用例，也可以直接导入类，在自己的 OJ 程序中按题面解析输入并调用算法。

## 克隆后运行

在仓库根目录执行以下命令，装好 Python 即可运行。

```bash
python run.py check
python run.py list
```

Linux/macOS 或 Git Bash 可用 `./run.sh check`，Windows PowerShell 可用 `.\run.ps1 check`。这些脚本也接受下文的 `list`、`example`、`run` 子命令。可以设置环境变量 `PYTHON` 指定解释器。执行 `python -m pip install .` 后也可以使用 `nju-graph` 命令。

### 给助教的用例入口

1. `python run.py list` 每行输出一个算法 ID。
2. `python run.py example dijkstra` 输出一个可以直接运行的 JSON 输入。所有命令都有样例及预期输出，见 [examples.json](graphlib_oj/examples.json)。
3. `python run.py run dijkstra case.json` 从文件读入一个对象，输出一行标准 JSON。输入文件接受 UTF-8 和 UTF-8 BOM。省略文件或使用 `-` 时从标准输入读取。
4. `python run.py check` 核对全部随库样例的输出，打印通过数。成功退出码为 0，样例不匹配为 1，输入错误为 2。正常结果写到 stdout，报错写到 stderr。

```bash
python run.py example dijkstra | python run.py run dijkstra -
```

例如，以下输入查询 0 到 3 的最短距离及路径。

```json
{"n":4,"directed":true,"edges":[[0,1,2],[0,2,4],[1,2,1],[2,3,3],[1,3,8]],"source":0,"target":3}
```

```json
{"distance":[0,2,3,6],"parent":[null,0,1,2],"parent_edge":[null,0,2,3],"path":{"vertices":[0,1,2,3],"edges":[0,2,3]}}
```

### 通用输入与返回约定

- 普通图共享字段 `n`、`edges`、`directed`。顶点编号从 0 到 n−1。边为 `[u,v]` 或 `[u,v,w]`，缺省权重为 1。缺省 `directed:false`，允许空图。
- 边 ID 按输入次序从 0 编号。平行边拥有各自的 ID。无向自环度数计 2。图操作和平面性按底层简单图处理。一般图最大基数匹配合并重边、跳过自环。一般图无点可配时使用空匹配。
- 单源加权路径输出 `distance`、`parent`、`parent_edge`。提供 `target` 时增加 `path`，内容为 `vertices` 与原边 ID `edges`。BFS 给 `order`、`distance`、`parent`，其 `path` 是顶点列表。不可达在 JSON 中为 `null`，Python 加权距离为 `math.inf`。
- 无可行解可能返回 `null`，例如欧拉迹不存在、匹配无法覆盖所有顶点。非法参数、负环、错误图类型按相应接口报错。多个最优解时可以用目标值和可行性判定结果。
- 整数权重优先用于 OJ。Python 整数不会发生定长整数溢出，浮点权重按 Python 浮点精度计算。流量和流费用使用整数。

## Python API 与对象职责

```python
from graphlib_oj import FlowNetwork,Graph,ShortestPaths,SpanningTrees

g=Graph(4,[(0,1,2),(0,2,4),(1,2,1),(2,3,3)],directed=True)
paths=ShortestPaths(g)
result=paths.dijkstra(0)
print(result.distance[3])
print(result.path_to(3)['vertices'])

network=FlowNetwork(3)
network.add_edge(0,1,3)
network.add_edge(1,2,2)
print(network.dinic(0,2).value)

tree=Graph(4,[(0,1,4),(1,2,2),(2,3,3),(0,3,9)])
print(SpanningTrees(tree).kruskal().weight)
```

| 对象 | 持有的数据与职责 |
| --- | --- |
| `Graph`、`Edge`、`GraphPair` | 图的邻接表、稳定边 ID，以及两图的增删边和惰性取补计数 |
| `Traversal`、`Connectivity`、`TwoSAT` | 复用图对象完成搜索、连通性和蕴含图求解 |
| `ShortestPaths`、`DaryHeap`、`PathResult` | 距离计算、索引堆和路径还原。一次调用的距离与前驱各自保存 |
| `SpanningTrees`、`DisjointSet`、`TreeIndex` | 最小或最大生成森林、路径压缩与按大小合并、树上倍增索引 |
| `FlowNetwork`、`ResidualArc`、`FlowResult` | 网络容量与费用。每次求解创建残量图，同一网络可以反复调用不同方法 |
| `BipartiteGraph`、`GeneralMatching`、`Assignment` | 管理匹配、覆盖和带权指派的模型及算法 |
| `Euler`、`Postman`、`TravelingSalesman` | 各自组合最短路、匹配、生成树或流，统一恢复路线 |
| `GraphSets`、`Coloring`、`Planarity` | 独立、覆盖、支配、点和边染色、平面图判定 |
| `cli.py` 中的普通函数 | 读取所需字段，创建对应对象，再调用一个算法方法。命令表把命令名对应到函数 |

`Graph.add_edge(u,v,w)` 返回新边 ID。若图经修改，需重新建立 `TreeIndex`。每个类都用普通的 `__init__` 初始化。在源码中，BFS 就是队列加邻接表，Dijkstra 就是小根堆加松弛，Kruskal 就是边排序加并查集。命令行只是这些类的一种调用方式。

## 课程覆盖与命令速查

周次依据《问求学习周历》3-1 至 3-13。实现对照《图论算法提纲 v2 加固版》《图论核心算法代码·精简版》与平面图 OJ 笔记。课内核心和提纲扩展均可从同一入口调用。V 为顶点数，E 为边数，Δ 为最大度。

### 3-1 至 3-4 · 基本操作、遍历、欧拉迹与连通度

| 命令 | 额外字段与输出 |
| --- | --- |
| `graph-ops` | `operation` 为 `complement`、`union`、`intersection`、`difference` 或 `symmetric-difference`。双图操作用 `other_edges`。返回简单图边表 |
| `graph-pair` | `n`，初始 `edges:[[side,u,v],...]`，`operations` 是 `["toggle",side,u,v]`、`["complement",side]`、`["counts"]` 的列表。返回每次查询的两图边数、交、并。side 取 0 或 1 |
| `disjoint-set` | 无权边表及 `queries:[[u,v],...]`，返回集合数与同集合判断 |
| `dfs`, `bfs` | DFS 可选 `source`，返回进入顺序、退出顺序与搜索树。BFS 必选 `sources`，可为单顶点或顶点列表，支持 `target` |
| `components`, `bipartite` | 连通分量。对有向图用 `weak:true` 求弱连通分量。二分性返回各点 0/1 染色，失败为 null |
| `isometric` | `vertices` 给诱导子图的顶点，检查所有保留顶点间的无权距离是否相同 |
| `lowlink`, `strong-orientation` | 无向图的割点、桥、点双块与块内边 ID、边双分量。强连通定向按原边 ID 返回有向端点，无解为 null |
| `euler` | Hierholzer，适用于有向或无向图。可选 `start`、`circuit:true`。返回顶点序列、边 ID 与总权 |
| `edge-connectivity`, `vertex-connectivity` | 分别用 Stoer–Wagner 收缩与拆点最大流。边连通度按重边条数计，点连通度按简单邻接。少于两点返回 0 |

DFS、BFS、low-link、Hierholzer 主过程均为 O(V+E)。全局边连通度使用 O(V³) 的矩阵实现，点连通度对不相邻点对运行最大流。平行边通过边 ID 区分，桥判断只跳过实际父边。

### 3-5 · 匹配

| 命令 | 输入与输出 |
| --- | --- |
| `hopcroft-karp`, `kuhn` | `left`、`right` 是左右部点数，`edges:[[u,v],...]` 分别按各部 0 基编号。输出 `size` 和 `pairs`。Kuhn 用单路增广，HK 用分层批量增广 |
| `bipartite-cover`, `bipartite-independent`, `bipartite-edge-cover` | 同上。König 最小点覆盖、其补集即最大独立集、匹配补边得到最小边覆盖。有孤立点时最小边覆盖为 null |
| `hungarian` | `matrix` 为 n×m 费用矩阵，n≤m，必须给每对左右点的费用。可选 `maximum:true`。返回指派与总权 |
| `blossom`, `minimum-edge-cover` | 无向图。一般图 Edmonds 缩花最大基数匹配，以及由最大匹配补边得到的最小边覆盖 |
| `weighted-perfect-matching` | 无向带权图的最小权完美匹配，无解返回 null。同一端点对保留最低权重。至多 16 个顶点用配对状压 DP，更大时用带权 Blossom |

Hopcroft–Karp 使用 O(V+E√V) 的分层增广。稠密指派使用 O(n²m) 的 Hungarian。缩花基数匹配、加权 Blossom 适合中等规模图。

### 3-6 至 3-8 · 最短路、生成树与赋权欧拉图

| 命令 | 额外字段与适用条件 |
| --- | --- |
| `dijkstra` | `source`，可选 `target`。非负权。默认二叉堆，`mode:"dense"` 线性扫描，`mode:"dary"` 使用索引 d 叉堆并支持 `arity` |
| `dary-dijkstra`, `dary-all-pairs` | 非负权，专门的 ε 稠密图入口。前者还接收 `source`、`target`。两者可选 `arity`，默认取 max(2,⌊E/V⌋) |
| `zero-one-bfs`, `dial` | 0/1 权用双端队列。Dial 用循环桶支持小非负整数权，可选 `max_weight`。两者均接收 `source`、可选 `target` |
| `bellman-ford`, `dag-shortest` | `source`、可选 `target`。前者检查从源点可达的负环，后者支持 DAG 的负边 |
| `floyd-warshall`, `floyd-path`, `johnson`, `min-plus-apsp` | 全源最短路。Floyd 附 `next` 矩阵，`floyd-path` 用 `source` 和 `target` 提取路径。Johnson 用势能重标权，min-plus 用反复平方。遇到负环报错 |
| `difference-constraints` | `n` 和 `constraints:[[u,v,bound],...]`，每条约束为 x[v]−x[u]≤bound。返回一组可行解，无解为 null |
| `kruskal`, `prim` | 均可用 `maximum:true`。Prim 支持 `dense:true`。Kruskal 支持小非负整数权的 `buckets:true`。返回总权、原边 ID、分量数 |
| `tree-queries`, `mst-bottleneck`, `second-mst` | 森林倍增接受 `queries:[[u,v],...]`，返回最近公共祖先和路径最大权。瓶颈路给 `u,v`。次小树可用 `strict:true` 只接受严格大于最小树的权重 |
| `postman-undirected` | Edmonds–Johnson。对奇度点求最短路并做最小权完美匹配，补边后恢复最优回路 |
| `postman-directed`, `postman-mixed` | 有向邮递员通过最小费用流平衡出入度。混合图用 `edges:[[u,v,w,directed],...]`，枚举必经无向边的方向并用最小费用流平衡，小规模精确解。两者使用非负整数权，混合图最多 14 条非自环无向边 |
| `tsp-nearest`, `tsp-double-tree`, `christofides`, `held-karp` | `matrix` 为对称非负距离矩阵，可选 `start`。最近邻可用 `two_opt:true`。双树和 Christofides 检查三角不等式，近似比为 2 和 3/2。Held–Karp 为精确算法，至多 18 点 |

二叉堆 Dijkstra 的惰性队列实现为 O((V+E)log(E+1))。稠密扫描为 O(V²+E)。d 叉堆的单源上界为 O((E+Vd)log₍d₎V)，固定 ε 的 ε 稠密图用推荐堆阶时单源为 O(E)。Floyd 为 O(V³)，Kruskal 为 O(E log E)。用 `strict:false` 查询次小生成树允许另一棵同权树。

### 3-9 至 3-10 · 有向图与网络流

| 命令 | 额外字段与输出 |
| --- | --- |
| `scc` | 有向图，默认 `method:"tarjan"`，也可用 `"kosaraju"`。返回强连通分量列表 |
| `toposort` | 有向无环图。默认 `method:"kahn"`，可用 `"dfs"` 求后序拓扑。含环时报错 |
| `closure` | `method` 可选 `bfs`、`dfs`、`dag` 或 `scc`，后两种使用整数位集。每行列出从该点可达的顶点，包括自己 |
| `2sat` | `n` 是变量数，`clauses:[[a,b],...]` 代表二元析取。文字用带符号的 **1 基编号**，例如 −2 代表变量 2 的否定。无解返回 null |
| `ford-fulkerson`, `edmonds-karp`, `dinic` | `n,s,t` 和 `edges:[[u,v,capacity],...]`。有向容量网络。输出 `value`、`edge_flow`、`source_side`、`cost`。最大流后 `source_side` 是最小割的源侧 |
| `min-cost-flow` | 追加整数费用 `edges:[[u,v,capacity,cost],...]`，可选 `limit`。返回上限内可推送的最大流及最小费用。允许负费用边，初始正容量子图须无负费用环 |

SCC 和拓扑为 O(V+E)。整数容量的 Ford–Fulkerson 为 O(EF)，Edmonds–Karp 为 O(VE²)，Dinic 的一般网络上界为 O(V²E)。最小费用流用 Bellman–Ford 初始势能及 Dijkstra 逐次增广。设置流量上限时，应比较 `value` 与 `limit`，以确认是否达到了指定流量。

### 3-11 至 3-13 · 独立、覆盖、支配、染色、平面性

| 命令 | 输入与输出 |
| --- | --- |
| `maximal-matching`, `edge-dominating-set`, `vertex-cover-2approx` | 极大匹配及其边支配用途，前两项返回边 ID，适用于无自环图。点覆盖返回顶点，简单图上为 2 近似 |
| `greedy-independent` | 选剩余度小的顶点并删闭邻域，返回极大独立集 |
| `dominating-set-greedy`, `dominating-set-textbook` | 前者在所有顶点中最大化新覆盖量，后者只在剩余顶点中取最大剩余度。均给可行支配集合 |
| `vertex-coloring` | 按度降序贪心，返回各顶点的颜色及颜色数。含自环返回 null |
| `misra-gries` | 简单无向图的 Δ+1 边染色，按原边顺序给颜色。用扇和双色交错链重染 |
| `dcec` | 二分无向图的 Δ 边染色，按原边顺序给颜色。奇数度先去满度点饱和匹配，偶数度用欧拉分治 |
| `bipartite-edge-coloring` | 左右部编号方式同 HK，使用双色交错链进行 Δ 染色。先合并平行边，返回实际边列表及颜色 |
| `planarity-dmp`, `planarity-lr` | 返回布尔值。DMP 先做点双分解，再逐步把片段嵌入可选面。LR 使用 Left–Right 判定 |

带权 Blossom 按提纲附录 E6 的数组和增广步骤实现。LR 沿用平面图 OJ 笔记的整数边号做法。无向邮递员与 Christofides 调用同一个最小权完美匹配方法。最近邻和 2-opt 为启发式算法。上述近似比对应度量 TSP 的双树和 Christofides。

## 文件位置

```text
graphlib_oj/model.py        图、边、并查集和图运算
graphlib_oj/traversal.py    搜索、强连通、双连通、拓扑与 2-SAT
graphlib_oj/paths.py        最短路、差分约束和 d 叉堆
graphlib_oj/trees.py        Prim、Kruskal、次小生成树和倍增
graphlib_oj/matching.py     二分图和一般图匹配、指派与覆盖
graphlib_oj/weighted_blossom.py  大规模完美匹配使用的带权缩花
graphlib_oj/flow.py         最大流、费用流、全局连通度
graphlib_oj/tours.py        欧拉迹、TSP、中国邮递员
graphlib_oj/structure.py    独立覆盖支配、染色、平面性
graphlib_oj/lr_planarity.py  Left–Right 平面性判定
graphlib_oj/cli.py          命令名、普通调用函数与 JSON 输入输出
graphlib_oj/examples.json   可直接交给运行脚本的样例和预期结果
```
