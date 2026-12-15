from collections import deque

from .matching import BipartiteGraph
from .model import Graph
from .traversal import Connectivity,Traversal


class GraphSets:
    def __init__(self,graph):
        graph.require(False)
        self.graph=graph

    def maximal_matching(self):
        used=set()
        picked=[]
        for e in self.graph.edges:
            if e.u!=e.v and e.u not in used and e.v not in used:
                used.update((e.u,e.v))
                picked.append(e.id)
        return picked

    def vertex_cover(self):
        edges=self.graph.edges
        picked=self.maximal_matching()
        cover={u for eid in picked for u in (edges[eid].u,edges[eid].v)}
        cover.update(e.u for e in edges if e.u==e.v)
        return sorted(cover)

    def _closed(self):
        g=self.graph
        closed=[{u} for u in range(g.n)]
        for u,v in g.simple_edge_set():
            closed[u].add(v)
            closed[v].add(u)
        return closed

    def greedy(self,kind):
        closed=self._closed()
        alive=set(range(self.graph.n))
        if kind=='independent':
            alive.difference_update(e.u for e in self.graph.edges if e.u==e.v)
        if kind not in ('independent','remaining-degree','set-cover'):
            raise ValueError('unknown greedy set algorithm')
        answer=[]
        while alive:
            candidates=range(self.graph.n) if kind=='set-cover' else alive
            sign=1 if kind=='independent' else -1
            u=min(candidates,key=lambda v:(sign*len(closed[v]&alive),v))
            answer.append(u)
            alive.difference_update(closed[u])
        return answer


class Coloring:
    def __init__(self,graph):
        graph.require(False)
        self.graph=graph

    def vertices(self):
        g=self.graph
        adjacency=[set() for _ in range(g.n)]
        for e in g.edges:
            if e.u==e.v:
                return None
            adjacency[e.u].add(e.v)
            adjacency[e.v].add(e.u)
        colors=[-1]*g.n
        for u in sorted(range(g.n),key=lambda v:(-len(adjacency[v]),v)):
            forbidden={colors[v] for v in adjacency[u]}
            colors[u]=next(c for c in range(len(adjacency[u])+1) if c not in forbidden)
        return {'count':max(colors,default=-1)+1,'colors':colors}

    def misra_gries(self):
        g=self.graph
        g.simple_edge_set(strict=True)
        edges=g.edges
        bound=max((g.degree(u) for u in range(g.n)),default=0)+1
        ends=[{} for _ in range(g.n)]
        colors=[-1]*len(edges)
        id_for=[{v:eid for v,_,eid in g.neighbors(u)} for u in range(g.n)]

        def missing(u):
            return next(c for c in range(bound) if c not in ends[u])

        def recolor(changes):
            for eid,_ in changes:
                u,v=edges[eid].u,edges[eid].v
                old=colors[eid]
                if old>=0:
                    del ends[u][old]
                    del ends[v][old]
            for eid,c in changes:
                u,v=edges[eid].u,edges[eid].v
                colors[eid]=c
                ends[u][c]=v
                ends[v][c]=u

        for e in edges:
            u=e.u
            fan=[e.v]
            seen={e.v}
            while True:
                beta=missing(fan[-1])
                w=ends[u].get(beta)
                if w is None or w in seen:
                    break
                fan.append(w)
                seen.add(w)
            alpha=missing(u)
            j=len(fan)-1
            if w is not None:
                j=fan.index(w)-1
                chain=[]
                x,c=u,beta
                reached=False
                while c in ends[x]:
                    y=ends[x][c]
                    next_c=alpha if c==beta else beta
                    chain.append((id_for[x][y],next_c))
                    x,c=y,next_c
                    reached|=x==fan[j]
                recolor(chain)
                if reached:
                    j=len(fan)-1
            ids=[id_for[u][v] for v in fan[:j+1]]
            new=[colors[eid] for eid in ids[1:]]+[beta]
            recolor(list(zip(ids,new)))
        return {'count':len(set(colors)),'colors':colors}

    def dcec(self):
        g=self.graph
        side=Traversal(g).bipartite()
        if side is None:
            raise ValueError('DCEC requires bipartite input')
        edges=g.edges
        colors=[-1]*len(edges)

        def solve(ids,start):
            if not ids:
                return
            by_vertex={}
            for eid in ids:
                e=edges[eid]
                by_vertex.setdefault(e.u,[]).append(eid)
                by_vertex.setdefault(e.v,[]).append(eid)
            delta=max(map(len,by_vertex.values()))
            if delta==1:
                for eid in ids:
                    colors[eid]=start
                return
            if delta%2:
                left={u:i for i,u in enumerate(u for u in sorted(by_vertex) if side[u]==0)}
                right={u:i for i,u in enumerate(u for u in sorted(by_vertex) if side[u]==1)}
                full={u for u,row in by_vertex.items() if len(row)==delta}
                grouped={}
                for eid in ids:
                    a,b=edges[eid].u,edges[eid].v
                    u,v=(b,a) if side[a] else (a,b)
                    grouped.setdefault((u,v),eid)
                by_pair={(left[u],right[v]):eid for (u,v),eid in grouped.items()}
                first=BipartiteGraph(len(left),len(right),((left[u],right[v]) for u,v in grouped if u in full))
                second=BipartiteGraph(len(left),len(right),((left[u],right[v]) for u,v in grouped if v in full))
                smaller={by_pair[p] for p in first.maximum_matching().pairs+second.maximum_matching().pairs}
                incident={}
                for eid in sorted(smaller):
                    e=edges[eid]
                    incident.setdefault(e.u,[]).append(eid)
                    incident.setdefault(e.v,[]).append(eid)
                chosen=set()
                for u in sorted(incident,key=lambda v:(len(incident[v]),v)):
                    walk=[]
                    x=u
                    while True:
                        eid=next((i for i in incident[x] if i in smaller),None)
                        if eid is None:
                            break
                        smaller.remove(eid)
                        walk.append(eid)
                        e=edges[eid]
                        x=e.u^e.v^x
                    for parity in (0,1):
                        part=walk[parity::2]
                        covered={v for eid in part for v in (edges[eid].u,edges[eid].v)}
                        required={v for eid in walk for v in (edges[eid].u,edges[eid].v) if v in full}
                        if required<=covered:
                            chosen.update(part)
                            break
                for eid in chosen:
                    colors[eid]=start
                if any(u in full and not any(eid in chosen for eid in row) for u,row in by_vertex.items()):
                    raise RuntimeError('DCEC failed to saturate a maximum-degree vertex')
                solve([eid for eid in ids if eid not in chosen],start+1)
                return
            original=sorted(by_vertex)
            index={u:i for i,u in enumerate(original)}
            size=len(original)
            augmented=Graph(size+2,((index[edges[eid].u],index[edges[eid].v]) for eid in ids))
            for u,row in by_vertex.items():
                if len(row)%2:
                    augmented.add_edge(index[u],size+1-side[u])
            if augmented.degree(size)%2:
                augmented.add_edge(size,size+1)
            # Pair the incident edges along each even Euler circuit.
            adj=[augmented.neighbors(u) for u in range(augmented.n)]
            used=set()
            halves=[[],[]]
            for root,row in enumerate(adj):
                for v,_,eid in row:
                    if eid in used:
                        continue
                    used.add(eid)
                    stack=[(root,None),(v,eid)]
                    circuit=[]
                    while stack:
                        x,k=stack[-1]
                        for y,_,j in adj[x]:
                            if j not in used:
                                used.add(j)
                                stack.append((y,j))
                                break
                        else:
                            stack.pop()
                            if k is not None:
                                circuit.append(k)
                    for parity,i in enumerate(circuit):
                        if i<len(ids):
                            halves[parity%2].append(ids[i])
            solve(halves[0],start)
            solve(halves[1],start+delta//2)

        solve(list(range(len(edges))),0)
        return {'count':len(set(colors)),'colors':colors}


class Planarity:
    def __init__(self,graph):
        graph.require(False)
        self.graph=graph

    def left_right(self):
        import networkx as nx
        g=nx.Graph()
        g.add_nodes_from(range(self.graph.n))
        g.add_edges_from(sorted(self.graph.simple_edge_set()))
        return nx.check_planarity(g)[0]

    def dmp(self):
        simple=Graph(self.graph.n,sorted(self.graph.simple_edge_set()))
        low=Connectivity(simple).lowlink()
        edges=simple.edges
        for vertices,ids in zip(low.blocks,low.block_edges):
            if len(vertices)<3:
                continue
            adj={u:[] for u in vertices}
            for eid in ids:
                e=edges[eid]
                adj[e.u].append((e.v,eid))
                adj[e.v].append((e.u,eid))
            if len(ids)>3*len(vertices)-6 or not self._embed(adj,edges,ids):
                return False
        return True

    @staticmethod
    def _path(adj,source,ends,forbidden,blocked=()):
        queue=deque([source])
        parent={source:(None,None)}
        while queue:
            u=queue.popleft()
            for v,eid in adj[u]:
                if v in parent or eid in blocked:
                    continue
                parent[v]=(u,eid)
                if v in ends:
                    vertices=[]
                    ids=[]
                    while v is not None:
                        vertices.append(v)
                        v,eid=parent[v]
                        if eid is not None:
                            ids.append(eid)
                    return vertices[::-1],ids[::-1]
                if v not in forbidden:
                    queue.append(v)
        return None

    @classmethod
    def _embed(cls,adj,edges,ids):
        eid=ids[0]
        first=edges[eid]
        cycle,path_ids=cls._path(adj,first.u,{first.v},set(),{eid})
        drawn=set(cycle)
        remaining=set(ids)-set(path_ids)-{eid}
        faces=[cycle,cycle[::-1]]
        while remaining:
            seen=set()
            segments=[]
            for eid in sorted(remaining):
                e=edges[eid]
                if e.u in drawn and e.v in drawn:
                    segments.append(({e.u,e.v},{eid}))
            for root in adj:
                if root in drawn or root in seen:
                    continue
                seen.add(root)
                stack=[root]
                attachments=set()
                segment=set()
                while stack:
                    u=stack.pop()
                    for v,eid in adj[u]:
                        if eid not in remaining:
                            continue
                        segment.add(eid)
                        if v in drawn:
                            attachments.add(v)
                        elif v not in seen:
                            seen.add(v)
                            stack.append(v)
                segments.append((attachments,segment))
            face_sets=list(map(set,faces))
            options=[]
            for attach,segment in segments:
                choices=[i for i,face in enumerate(face_sets) if attach<=face]
                if not choices:
                    return False
                options.append((choices,attach,segment))
            choices,attach,segment=min(options,key=lambda x:len(x[0]))
            k=choices[0]
            start=min(attach)
            local={u:[(v,i) for v,i in row if i in segment] for u,row in adj.items()}
            path,path_ids=cls._path(local,start,attach-{start},drawn)
            a,b=faces[k].index(path[0]),faces[k].index(path[-1])
            if a>b:
                a,b=b,a
                path.reverse()
            face=faces[k]
            faces[k]=face[a:b+1]+path[-2:0:-1]
            faces.append(face[b:]+face[:a+1]+path[1:-1])
            drawn.update(path)
            remaining.difference_update(path_ids)
        return True
