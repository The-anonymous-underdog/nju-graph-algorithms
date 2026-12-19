from collections import deque

from .model import Graph,integer


class SearchResult:
    def __init__(self,order,distance,parent):
        self.order=order
        self.distance=distance
        self.parent=parent

    def path_to(self,target):
        if type(target) is not int or not 0<=target<len(self.parent):
            raise ValueError('target outside graph')
        if self.distance[target] is None:
            return None
        path=[]
        while target is not None:
            path.append(target)
            target=self.parent[target]
        return path[::-1]


class Traversal:
    def __init__(self,graph):
        self.graph=graph

    def bfs(self,sources):
        g=self.graph
        if type(sources) is int:
            sources=[sources]
        parent=[None]*g.n
        distance=[None]*g.n
        queue=deque()
        for u in sources:
            if distance[g.vertex(u)] is None:
                distance[u]=0
                queue.append(u)
        order=[]
        while queue:
            u=queue.popleft()
            order.append(u)
            for v,_,_ in g.neighbors(u):
                if distance[v] is None:
                    distance[v]=distance[u]+1
                    parent[v]=u
                    queue.append(v)
        return SearchResult(order,distance,parent)

    def _forest(self,roots,blocked=()):
        g=self.graph
        seen=set()
        finish=[]
        groups=[]
        for root in roots:
            if root in seen:
                continue
            group=[root]
            groups.append(group)
            seen.add(root)
            stack=[(root,g.neighbors(root))]
            while stack:
                u,row=stack[-1]
                item=next(row,None)
                if item is None:
                    finish.append(u)
                    stack.pop()
                    continue
                v,_,eid=item
                if v in seen or eid in blocked:
                    continue
                seen.add(v)
                group.append(v)
                stack.append((v,g.neighbors(v)))
        return groups,finish

    def dfs(self,source=None):
        roots=range(self.graph.n) if source is None else [self.graph.vertex(source)]
        groups,finish=self._forest(roots)
        return {'order':[u for group in groups for u in group],'finish':finish,'trees':groups}

    def components(self,weak=False):
        g=self.graph
        if g.directed:
            if not weak:
                raise ValueError('use weak=True for weak components of a directed graph')
            g=Graph(g.n,((e.u,e.v) for e in g.edges))
        groups,_=Traversal(g)._forest(range(g.n))
        return groups

    def bipartite(self,method='bfs'):
        if method not in ('bfs','dfs'):
            raise ValueError('coloring method must be bfs or dfs')
        g=self.graph
        g.require(False)
        color=[None]*g.n
        for root in range(g.n):
            if color[root] is not None:
                continue
            color[root]=0
            pending=deque([root])
            take=pending.popleft if method=='bfs' else pending.pop
            while pending:
                u=take()
                for v,_,_ in g.neighbors(u):
                    if color[v] is None:
                        color[v]=1-color[u]
                        pending.append(v)
                    elif color[v]==color[u]:
                        return None
        return color

    def topological(self,method='kahn'):
        g=self.graph
        g.require(True)
        if method=='dfs':
            _,finish=self._forest(range(g.n))
            order=finish[::-1]
            rank={u:i for i,u in enumerate(order)}
            if any(rank[u]>=rank[v] for u,v,_,_ in g.arcs()):
                raise ValueError('graph has a directed cycle')
            return order
        if method!='kahn':
            raise ValueError('method must be kahn or dfs')
        degree=[0]*g.n
        for _,v,_,_ in g.arcs():
            degree[v]+=1
        queue=deque(u for u in range(g.n) if degree[u]==0)
        order=[]
        while queue:
            u=queue.popleft()
            order.append(u)
            for v,_,_ in g.neighbors(u):
                degree[v]-=1
                if degree[v]==0:
                    queue.append(v)
        if len(order)!=g.n:
            raise ValueError('graph has a directed cycle')
        return order

    def _warshall(self):
        g=self.graph
        masks=[1<<u for u in range(g.n)]
        for u,v,_,_ in g.arcs():
            masks[u]|=1<<v
        for k in range(g.n):
            bit=1<<k
            through=masks[k]
            for u in range(g.n):
                if masks[u]&bit:
                    masks[u]|=through
        return masks

    def closure(self,method='bfs',queries=None):
        g=self.graph
        if method=='warshall':
            masks=self._warshall()
            if queries is not None:
                return [bool(masks[g.vertex(u)]&(1<<g.vertex(v))) for u,v in queries]
            return [[v for v in range(g.n) if mask>>v&1] for mask in masks]
        if queries is not None:
            pairs=[(g.vertex(u),g.vertex(v)) for u,v in queries]
            if method in ('bfs','dfs'):
                targets={}
                for u,v in pairs:
                    targets.setdefault(u,set()).add(v)
                for u,wanted in targets.items():
                    reached=self.bfs(u).order if method=='bfs' else self.dfs(u)['order']
                    targets[u]=wanted.intersection(reached)
                return [v in targets[u] for u,v in pairs]
            masks=self._closure_masks(method)
            return [bool(masks[u]&(1<<v)) for u,v in pairs]
        if method=='bfs':
            return [sorted(self.bfs(u).order) for u in range(g.n)]
        if method=='dfs':
            return [sorted(self.dfs(u)['order']) for u in range(g.n)]
        masks=self._closure_masks(method)
        rows={}
        for mask in masks:
            if mask not in rows:
                rows[mask]=[v for v in range(g.n) if mask>>v&1]
        return [rows[mask].copy() for mask in masks]

    def _closure_masks(self,method):
        g=self.graph
        if method=='dag':
            masks=[1<<u for u in range(g.n)]
            for u in reversed(self.topological()):
                for v,_,_ in g.neighbors(u):
                    masks[u]|=masks[v]
            return masks
        if method=='scc':
            groups=Connectivity(g).scc()
            component=[0]*g.n
            masks=[0]*len(groups)
            for i,group in enumerate(groups):
                for u in group:
                    component[u]=i
                    masks[i]|=1<<u
            # Tarjan releases sinks first, so every successor mask is complete.
            for i,group in enumerate(groups):
                for u in group:
                    for v,_,_ in g.neighbors(u):
                        masks[i]|=masks[component[v]]
            return [masks[i] for i in component]
        raise ValueError('method must be bfs, dfs, dag, scc or warshall')

    def isometric(self,vertices):
        g=self.graph
        h,original=g.induced(vertices)
        ht=Traversal(h)
        for i,u in enumerate(original):
            full=self.bfs(u).distance
            part=ht.bfs(i).distance
            if any(part[j]!=full[v] for j,v in enumerate(original)):
                return False
        return True


class LowLinkResult:
    def __init__(self,articulation,bridges,blocks,block_edges,edge_components,orientation):
        self.articulation=articulation
        self.bridges=bridges
        self.blocks=blocks
        self.block_edges=block_edges
        self.edge_components=edge_components
        self.orientation=orientation


class Connectivity(Traversal):
    def dfscv(self):
        """Return cut vertices, bridge IDs and one-based DFS timestamps."""
        result=self.lowlink(include_dfs_times=True)
        return {'articulation':result.articulation,'bridges':result.bridges,
                'dfn':result.dfn,'low':result.low}

    def lowlink(self,*,include_dfs_orientation=False,include_dfs_times=False):
        g=self.graph
        g.require(False)
        edges=g.edges
        entered=[-1]*g.n
        low=[0]*g.n
        parent=[-1]*g.n
        children=[0]*g.n
        orientation=[None]*len(edges)
        edge_stack=[]
        blocks=[]
        block_edges=[]
        bridges=[]
        cuts=set()
        clock=0
        roots=0

        def add_block(ids,isolated=None):
            block_edges.append(sorted(ids))
            if isolated is None:
                blocks.append(sorted({u for eid in ids for u in (edges[eid].u,edges[eid].v)}))
            else:
                blocks.append([isolated])

        for root in range(g.n):
            if entered[root]>=0:
                continue
            roots+=1
            entered[root]=low[root]=clock
            clock+=1
            if g.degree(root)==0:
                add_block([],root)
            stack=[(root,-1,g.neighbors(root))]
            while stack:
                u,tree_edge,row=stack[-1]
                item=next(row,None)
                if item is None:
                    stack.pop()
                    p=parent[u]
                    if p<0:
                        if children[u]>1:
                            cuts.add(u)
                        continue
                    low[p]=min(low[p],low[u])
                    if low[u]>entered[p]:
                        bridges.append(tree_edge)
                    if low[u]>=entered[p]:
                        if parent[p]>=0:
                            cuts.add(p)
                        start=len(edge_stack)-1
                        while edge_stack[start]!=tree_edge:
                            start-=1
                        add_block(edge_stack[start:])
                        del edge_stack[start:]
                    continue
                v,_,eid=item
                if orientation[eid] is not None:
                    continue
                orientation[eid]=(u,v)
                if u==v:
                    add_block([eid])
                elif entered[v]<0:
                    parent[v]=u
                    children[u]+=1
                    edge_stack.append(eid)
                    entered[v]=low[v]=clock
                    clock+=1
                    stack.append((v,eid,g.neighbors(v)))
                else:
                    edge_stack.append(eid)
                    low[u]=min(low[u],entered[v])
        groups,_=self._forest(range(g.n),set(bridges))
        result=LowLinkResult(sorted(cuts),sorted(bridges),blocks,block_edges,groups,
                             orientation if roots<=1 and not bridges else None)
        if include_dfs_orientation:
            result.dfs_orientation=orientation
        if include_dfs_times:
            result.dfn=[time+1 for time in entered]
            result.low=[time+1 for time in low]
        return result

    def scc(self,method='tarjan'):
        g=self.graph
        g.require(True)
        if method=='kosaraju':
            _,finish=self._forest(range(g.n))
            return Traversal(g.transpose())._forest(reversed(finish))[0]
        if method!='tarjan':
            raise ValueError('method must be tarjan or kosaraju')
        index=[-1]*g.n
        low=[0]*g.n
        active=[]
        on_stack=[False]*g.n
        groups=[]
        clock=0
        for root in range(g.n):
            if index[root]>=0:
                continue
            index[root]=low[root]=clock
            clock+=1
            active.append(root)
            on_stack[root]=True
            stack=[(root,g.neighbors(root))]
            while stack:
                u,row=stack[-1]
                item=next(row,None)
                if item is None:
                    stack.pop()
                    if stack:
                        p=stack[-1][0]
                        low[p]=min(low[p],low[u])
                    if low[u]==index[u]:
                        group=[]
                        while True:
                            v=active.pop()
                            on_stack[v]=False
                            group.append(v)
                            if v==u:
                                break
                        groups.append(group)
                    continue
                v,_,_=item
                if index[v]<0:
                    index[v]=low[v]=clock
                    clock+=1
                    active.append(v)
                    on_stack[v]=True
                    stack.append((v,g.neighbors(v)))
                elif on_stack[v]:
                    low[u]=min(low[u],index[v])
        return groups


class TwoSAT:
    def __init__(self,n):
        self.n=integer(n,'variables')
        self.graph=Graph(2*n,directed=True)

    def add_clause(self,a,b):
        """Signed, one-based literals: -2 means NOT variable 2."""
        ids=[]
        for literal in (a,b):
            if type(literal) is not int or not 1<=abs(literal)<=self.n:
                raise ValueError('invalid 2-SAT literal')
            ids.append(2*(abs(literal)-1)+(literal<0))
        u,v=ids
        self.graph.add_edge(u^1,v)
        self.graph.add_edge(v^1,u)

    def solve(self):
        rank=[0]*(2*self.n)
        for i,group in enumerate(Connectivity(self.graph).scc()):
            for u in group:
                rank[u]=i
        if any(rank[2*u]==rank[2*u+1] for u in range(self.n)):
            return None
        return [rank[2*u]<rank[2*u+1] for u in range(self.n)]
