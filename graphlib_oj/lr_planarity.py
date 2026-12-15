"""Python port of the existing edge-ID LR implementation.

Algorithm: Ulrik Brandes, The Left-Right Planarity Test.
NetworkX reference: https://networkx.org/documentation/stable/_modules/networkx/algorithms/planarity.html

Copyright (c) 2004-2025, NetworkX Developers
Aric Hagberg <hagberg@lanl.gov>
Dan Schult <dschult@colgate.edu>
Pieter Swart <swart@lanl.gov>
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
1. Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions and the following disclaimer in the
   documentation and/or other materials provided with the distribution.
3. Neither the name of the NetworkX Developers nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.
"""


class Interval:
    def __init__(self,low=-1,high=-1):
        self.low=low
        self.high=high

    def empty(self):
        return self.low==-1


class Conflict:
    def __init__(self):
        self.left=Interval()
        self.right=Interval()

    def swap(self):
        self.left,self.right=self.right,self.left


class LRPlanarity:
    """Brandes's Left–Right test. The arrays are indexed by DFS edge ID."""

    def __init__(self,graph):
        self.n=graph.n
        edges=sorted(graph.simple_edge_set())
        self.m=len(edges)
        self.adj=[[] for _ in range(self.n)]
        self.out=[[] for _ in range(self.n)]
        self.start=[]
        self.end=[]
        for eid,(u,v) in enumerate(edges):
            self.start.append(u)
            self.end.append(v)
            self.adj[u].append(eid)
            self.adj[v].append(eid)
        self.height=[-1]*self.n
        self.parent=[-1]*self.n
        self.low=[0]*self.m
        self.low2=[0]*self.m
        self.nesting=[0]*self.m
        self.ref=[-1]*self.m
        self.low_edge=[-1]*self.m
        self.bottom=[0]*self.m
        self.seen=[False]*self.m
        self.conflicts=[]

    def _finish_edge(self,e):
        u=self.start[e]
        p=self.parent[u]
        self.nesting[e]=2*self.low[e]+int(self.low2[e]<self.height[u])
        if p<0:
            return
        a,b=self.low[e],self.low[p]
        if a<b:
            self.low2[p]=min(b,self.low2[e])
            self.low[p]=a
        elif a>b:
            self.low2[p]=min(self.low2[p],a)
        else:
            self.low2[p]=min(self.low2[p],self.low2[e])

    def _orient(self,root):
        rows=[iter(self.adj[root])]
        vertices=[root]
        while vertices:
            u=vertices[-1]
            e=next(rows[-1],-1)
            if e<0:
                rows.pop()
                vertices.pop()
                if self.parent[u]>=0:
                    self._finish_edge(self.parent[u])
                continue
            if self.seen[e]:
                continue
            self.seen[e]=True
            a,b=self.start[e],self.end[e]
            v=b if a==u else a
            self.start[e],self.end[e]=u,v
            self.low[e]=self.low2[e]=self.height[u]
            if self.height[v]<0:
                self.parent[v]=e
                self.height[v]=self.height[u]+1
                vertices.append(v)
                rows.append(iter(self.adj[v]))
            else:
                self.low[e]=self.height[v]
                self._finish_edge(e)

    def _interleaves(self,interval,e):
        return not interval.empty() and self.low[interval.high]>self.low[e]

    def _link(self,u,v):
        if u>=0:
            self.ref[u]=v

    def _combine(self,e,p):
        # First merge intervals from this branch. Then compare with earlier branches.
        merged=Conflict()
        while len(self.conflicts)>self.bottom[e]:
            pair=self.conflicts.pop()
            if not pair.left.empty():
                pair.swap()
            if not pair.left.empty():
                return False
            if self.low[pair.right.low]>self.low[p]:
                if merged.right.empty():
                    merged.right=pair.right
                else:
                    self._link(merged.right.low,pair.right.high)
                merged.right.low=pair.right.low
            else:
                self._link(pair.right.low,self.low_edge[p])
        while self.conflicts:
            pair=self.conflicts[-1]
            if not (self._interleaves(pair.left,e) or self._interleaves(pair.right,e)):
                break
            self.conflicts.pop()
            if self._interleaves(pair.right,e):
                pair.swap()
            if self._interleaves(pair.right,e):
                return False
            self._link(merged.right.low,pair.right.high)
            if not pair.right.empty():
                merged.right.low=pair.right.low
            if merged.left.empty():
                merged.left=pair.left
            else:
                self._link(merged.left.low,pair.left.high)
            merged.left.low=pair.left.low
        if not merged.left.empty() or not merged.right.empty():
            self.conflicts.append(merged)
        return True

    def _lowest(self,pair):
        if pair.left.empty():
            return self.low[pair.right.low]
        if pair.right.empty():
            return self.low[pair.left.low]
        return min(self.low[pair.left.low],self.low[pair.right.low])

    def _trim(self,e):
        u=self.start[e]
        while self.conflicts and self._lowest(self.conflicts[-1])==self.height[u]:
            self.conflicts.pop()
        if self.conflicts:
            pair=self.conflicts[-1]
            for current,other in ((pair.left,pair.right),(pair.right,pair.left)):
                while current.high>=0 and self.end[current.high]==u:
                    current.high=self.ref[current.high]
                if current.high<0 and current.low>=0:
                    self._link(current.low,other.low)
                    current.low=-1
        if self.low[e]<self.height[u]:
            pair=self.conflicts[-1]
            a,b=pair.left.high,pair.right.high
            self.ref[e]=a if a>=0 and (b<0 or self.low[a]>self.low[b]) else b

    def _accept_edge(self,e):
        u=self.start[e]
        p=self.parent[u]
        if self.low[e]>=self.height[u]:
            return True
        if e==self.out[u][0]:
            self.low_edge[p]=self.low_edge[e]
            return True
        return self._combine(e,p)

    def _test(self,root):
        rows=[iter(self.out[root])]
        vertices=[root]
        while vertices:
            u=vertices[-1]
            e=next(rows[-1],-1)
            if e<0:
                vertices.pop()
                rows.pop()
                p=self.parent[u]
                if p>=0:
                    self._trim(p)
                    if not self._accept_edge(p):
                        return False
                continue
            v=self.end[e]
            self.bottom[e]=len(self.conflicts)
            if self.parent[v]==e:
                vertices.append(v)
                rows.append(iter(self.out[v]))
            else:
                self.low_edge[e]=e
                pair=Conflict()
                pair.right=Interval(e,e)
                self.conflicts.append(pair)
                if not self._accept_edge(e):
                    return False
        return True

    def solve(self):
        if self.n>=3 and self.m>3*self.n-6:
            return False
        roots=[]
        for u in range(self.n):
            if self.height[u]<0:
                self.height[u]=0
                roots.append(u)
                self._orient(u)
        order=[[] for _ in range(2*self.n+1)]
        for e in range(self.m):
            order[self.nesting[e]].append(e)
        for bucket in order:
            for e in bucket:
                self.out[self.start[e]].append(e)
        return all(self._test(root) for root in roots)
