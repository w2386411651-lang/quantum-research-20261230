"""Prove upward closure of the four-query set at N=34,35,36,37.

Run python -B verify_angle_first.py without -O. Requires only the standard
library and two sibling files: verify_angle_counterexample.py (integer checker)
and angle_first_certificates.py (data). The statements for zero through three
queries and for N<=33 follow from the previous volume.
"""
import sys
sys.dont_write_bytecode = True
from angle_first_certificates import YES, NO
from verify_angle_counterexample import partitions, certify_yes, certify_no, dominates


def unique(p):
    for i,a in enumerate(p):
        if not i or p[i-1]!=a:
            yield i,a


def only_merges(p):
    for i,a in unique(p):
        rest = p[:i]+p[i+1:]
        for j,b in unique(rest):
            if b<=a:
                yield tuple(sorted(rest[:j]+rest[j+1:]+(a+b,),reverse=True))


def only_splits(p):
    for i,a in unique(p):
        rest = p[:i]+p[i+1:]
        for b in range(1,a//2+1):
            yield tuple(sorted(rest+(a-b,b),reverse=True))


def deletions(p):
    for i,a in unique(p):
        rest = p[:i]+p[i+1:]
        yield tuple(sorted(rest+((a-1,) if a>1 else ()),reverse=True))


def unit_moves(p):
    """One unit from a shorter (or equal-length) block to a longer one."""
    for i,a in unique(p):
        rest = p[:i]+p[i+1:]
        for j,b in unique(rest):
            if b<=a:
                tail = rest[:j]+rest[j+1:]
                yield tuple(sorted(tail+(a+1,)+((b-1,) if b>1 else ()),reverse=True))


def closure(seeds, generate):
    seen = set(seeds)
    work = list(seen)
    while work:
        for q in generate(work.pop()):
            if q not in seen:
                seen.add(q)
                work.append(q)
    return seen


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    assert len(YES)==42 and len(NO)==114
    assert not (YES.keys() & NO.keys())
    assert all(34<=sum(p)<=37 for p in (*YES,*NO))
    for p,z in YES.items():
        certify_yes(p,z)
    bounds = {p:certify_no(p,z) for p,z in NO.items()}
    print("YES, NO, maximum dual bound:",len(YES),len(NO),max(bounds.values()),flush=True)
    # Independent enumeration count by the usual additive partition recurrence.
    count = [1]+[0]*37
    for a in range(1,38):
        for n in range(a,38):
            count[n] += count[n-a]
    expected = {34:(12174,136),35:(14271,612),36:(16139,1838),37:(17401,4236)}
    last_no = set()
    total = edges = 0
    for n in range(34,38):
        parts = set(partitions(n))
        assert len(parts)==count[n]
        assert all(sum(p)==n and tuple(sorted(p,reverse=True))==p and min(p)>0 for p in parts)
        # No dominance information enters the decision of any single row.
        seed_y = {p for p in YES if sum(p)==n}
        seed_n = {p for p in NO if sum(p)==n}
        yes = closure(seed_y,only_merges)
        via_del = {p for p in parts if any(q in last_no for q in deletions(p))}
        no = closure(seed_n|via_del,only_splits)
        assert not (yes & no)
        assert (yes | no)==parts
        assert (len(yes),len(no)) == expected[n]
        tested = 0
        # It suffices to check the unit transfers generating majorization.
        for p in yes:
            for q in set(unit_moves(p)):
                assert q!=p and dominates(q,p)
                assert q in yes, (p,q)
                tested += 1
        print(n,len(parts),len(yes),len(no),len(seed_y),len(seed_n),tested,flush=True)
        last_no = no
        total += len(parts)
        edges += tested
    print("All partitions, unit moves from feasible partitions:",total,edges)
    print("PASS")


if __name__=="__main__":
    main()
