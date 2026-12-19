from collections import deque
from heapq import heapify,heappop,heappush

from .lr_planarity import LRPlanarity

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

    def edge_dominating_set(self):
        picked=self.maximal_matching()
        edges=self.graph.edges
        covered={u for eid in picked for u in (edges[eid].u,edges[eid].v)}
        for e in edges:
            if e.u==e.v and e.u not in covered:
                picked.append(e.id)
                covered.add(e.u)
        return picked

    def _closed(self):
        g=self.graph
        closed=[{u} for u in range(g.n)]
        for u,v in g.simple_edge_set():
            closed[u].add(v)
            closed[v].add(u)
        return closed

    def greedy(self,kind):
        if kind not in ('independent','remaining-degree','set-cover'):
            raise ValueError('unknown greedy set algorithm')
        closed=self._closed()
        alive=set(range(self.graph.n))
        if kind=='independent':
            alive.difference_update(e.u for e in self.graph.edges if e.u==e.v)
        can_reuse=kind=='set-cover'
        sign=1 if kind=='independent' else -1
        score=[len(row&alive) for row in closed]
        queue=[(sign*score[u],u) for u in range(self.graph.n) if can_reuse or u in alive]
        heapify(queue)
        answer=[]
        while alive:
            key,u=heappop(queue)
            if key!=sign*score[u] or (not can_reuse and u not in alive):
                continue
            answer.append(u)
            removed=closed[u]&alive
            alive.difference_update(removed)
            # Each removed vertex stops contributing to its neighbors' scores.
            for x in removed:
                for v in closed[x]:
                    if can_reuse or v in alive:
                        score[v]-=1
                        heappush(queue,(sign*score[v],v))
        return answer


class FreeColors:
    def __init__(self,degree):
        self.degree=degree
        self.neighbors=[{} for _ in degree]
        self.head=[0]*len(degree)
        self.prev=[list(range(-1,d)) for d in degree]
        self.next=[list(range(1,d+1))+[-1] for d in degree]

    def take(self,u,color,v):
        self.neighbors[u][color]=v
        if color>self.degree[u]:
            return
        a,b=self.prev[u][color],self.next[u][color]
        if a<0:
            self.head[u]=b
        else:
            self.next[u][a]=b
        if b>=0:
            self.prev[u][b]=a

    def release(self,u,color):
        del self.neighbors[u][color]
        if color>self.degree[u]:
            return
        first=self.head[u]
        self.prev[u][color]=-1
        self.next[u][color]=first
        if first>=0:
            self.prev[u][first]=color
        self.head[u]=color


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
        # Of the degree[u]+1 local colors, at least one is always unused.
        free=FreeColors([g.degree(u) for u in range(g.n)])
        ends=free.neighbors
        colors=[-1]*len(edges)
        id_for=[{v:eid for v,_,eid in g.neighbors(u)} for u in range(g.n)]

        def recolor(changes):
            for eid,_ in changes:
                u,v=edges[eid].u,edges[eid].v
                old=colors[eid]
                if old>=0:
                    free.release(u,old)
                    free.release(v,old)
            for eid,c in changes:
                u,v=edges[eid].u,edges[eid].v
                colors[eid]=c
                free.take(u,c,v)
                free.take(v,c,u)

        for e in edges:
            u=e.u
            fan=[e.v]
            seen={e.v}
            while True:
                beta=free.head[fan[-1]]
                w=ends[u].get(beta)
                if w is None or w in seen:
                    break
                fan.append(w)
                seen.add(w)
            alpha=free.head[u]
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
        return LRPlanarity(self.graph).solve()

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
            if len(ids)>3*len(vertices)-6 or not DMPBlock(adj,edges,ids).solve():
                return False
        return True


class DMPFragment:
    def __init__(self,edges,attachments):
        self.edges=edges
        self.attachments=attachments
        self.faces=set()


class DMPBlock:
    def __init__(self,adj,edges,ids):
        self.adj=adj
        self.edges=edges
        self.ids=ids
        self.drawn=set()
        self.used=set()

    def _fragments(self,ids):
        fragments=[]
        seeds=[]
        for eid in ids:
            if eid in self.used:
                continue
            e=self.edges[eid]
            if e.u in self.drawn and e.v in self.drawn:
                fragments.append(DMPFragment({eid},{e.u,e.v}))
            else:
                if e.u not in self.drawn:
                    seeds.append(e.u)
                if e.v not in self.drawn:
                    seeds.append(e.v)
        seen=set()
        for root in seeds:
            if root in seen:
                continue
            queue=[root]
            seen.add(root)
            edges=set()
            attachments=set()
            for u in queue:
                for v,eid in self.adj[u]:
                    if eid in self.used:
                        continue
                    edges.add(eid)
                    if v in self.drawn:
                        attachments.add(v)
                    elif v not in seen:
                        seen.add(v)
                        queue.append(v)
            fragments.append(DMPFragment(edges,attachments))
        return fragments

    def _path(self,source,ends,allowed):
        parent={source:(None,None)}
        queue=deque([source])
        while queue:
            u=queue.popleft()
            for v,eid in self.adj[u]:
                if v in parent or eid not in allowed:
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
                if v not in self.drawn:
                    queue.append(v)
        return None

    def solve(self):
        eid=self.ids[0]
        first=self.edges[eid]
        cycle,path_ids=self._path(first.u,{first.v},set(self.ids)-{eid})
        self.drawn.update(cycle)
        self.used.update(path_ids)
        self.used.add(eid)
        faces=[cycle,cycle[::-1]]
        fragments=self._fragments(self.ids)
        for fragment in fragments:
            fragment.faces={0,1}
        while fragments:
            index=min(range(len(fragments)),key=lambda i:len(fragments[i].faces))
            fragment=fragments.pop(index)
            if not fragment.faces or len(fragment.attachments)<2:
                return False
            face_id=min(fragment.faces)
            source=min(fragment.attachments)
            path,path_ids=self._path(source,fragment.attachments-{source},fragment.edges)
            face=faces[face_id]
            a,b=face.index(path[0]),face.index(path[-1])
            if a>b:
                a,b=b,a
                path.reverse()
            left=face[a:b+1]+path[-2:0:-1]
            right=face[b:]+face[:a+1]+path[1:-1]
            new_id=len(faces)
            faces[face_id]=left
            faces.append(right)
            left,right=set(left),set(right)

            # Other fragments retain their choices except for the face that was split.
            for other in fragments:
                if face_id in other.faces:
                    if not other.attachments<=left:
                        other.faces.remove(face_id)
                    if other.attachments<=right:
                        other.faces.add(new_id)
                    if not other.faces:
                        return False

            self.drawn.update(path)
            self.used.update(path_ids)
            if len(path_ids)==len(fragment.edges):
                continue
            # Only the chosen fragment can split, and its new pieces touch the new path.
            for piece in self._fragments(sorted(fragment.edges)):
                if piece.attachments<=left:
                    piece.faces.add(face_id)
                if piece.attachments<=right:
                    piece.faces.add(new_id)
                if not piece.faces or len(piece.attachments)<2:
                    return False
                fragments.append(piece)
        return True
