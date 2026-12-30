"""Synthetic examples of the deletion test. These examples contain no study observations."""
from heapq import heappop, heappush
from math import inf, isfinite

def distance(graph, start, end, excluded=None):
    adj = {}
    for edge, (u,v,w) in graph.items():
        if edge == excluded:
            continue
        if w <= 0:
            raise ValueError('All lengths must be positive')
        adj.setdefault(u,[]).append((v,w))
        adj.setdefault(v,[]).append((u,w))
    todo = [(0,start)]
    d = {start:0}
    while todo:
        x,u = heappop(todo)
        if x > d[u]:
            continue
        if u==end:
            return x
        for v,w in adj.get(u,()):
            if x+w < d.get(v,inf):
                d[v] = x+w
                heappush(todo,(x+w,v))
    return inf

def depends(graph,pair,remaining):
    baseline = distance(graph,*pair)
    if not isfinite(baseline) or not remaining <= graph.keys():
        raise ValueError('Check endpoints and remaining links')
    return {e for e in remaining if distance(graph,*pair,excluded=e)>baseline+1e-9}

if __name__ == '__main__':
    graph = {'a':('O','A',1),'b':('A','D',1),'c':('O','B',1),'d':('B','D',1)}
    pair = ('O','D')
    # With a tie, neither route is indispensable. Editing a can make c indispensable.
    after = {e:graph[e] for e in graph if e!='a'}
    assert distance(graph,*pair)==distance(after,*pair)==2
    assert depends(graph,pair,{'c'})==set()
    assert depends(after,pair,{'c'})=={'c'}
    # The shortest distance may increase while exposure stays positive on a different link.
    g0 = dict(graph,d=('B','D',2))
    g1 = dict(g0,a=('O','A',3))
    assert depends(g0,pair,{'b','c'})=={'b'}
    assert depends(g1,pair,{'b','c'})=={'c'}
    print('PASS. Equal alternatives, disconnection and a change of dependent link.')
