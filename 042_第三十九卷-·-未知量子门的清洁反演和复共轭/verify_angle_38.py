"""Enumerate every strict majorization reversal for N=38.

Python 3.10+, standard library only. Run python -B verify_angle_38.py without
-O alongside verify_angle_counterexample.py, verify_angle_first.py and both
angle_first_certificates.py and angle_38_certificates.py. Prior threshold
monotonicity up to three queries is used separately in the paper.
"""
import sys
sys.dont_write_bytecode = True
from verify_angle_first import (closure,only_merges,only_splits,unit_moves,deletions,
                                partitions,certify_yes,certify_no,dominates,NO as PREV_NO)
from angle_38_certificates import YES,NO


def previous_no():
    # Independently reconstruct the needed earlier exclusions. No earlier
    # feasibility result or conjectured monotonicity is assumed here.
    for p,z in PREV_NO.items():
        certify_no(p,z)
    last_no = set()
    for n in range(34,38):
        seed = {p for p in PREV_NO if sum(p)==n}
        via = {p for p in partitions(n) if any(q in last_no for q in deletions(p))}
        last_no = closure(seed|via,only_splits)
    assert len(last_no)==4236
    return last_no


def classify():
    last_no = previous_no()
    assert len(YES)==22 and len(NO)==99
    assert all(sum(p)==38 for p in (*YES,*NO))
    for p,z in YES.items():
        certify_yes(p,z)
    bounds = {p:certify_no(p,z) for p,z in NO.items()}
    print("38: YES, NO, maximum dual bound:",len(YES),len(NO),max(bounds.values()))
    parts = set(partitions(38))
    assert len(parts)==26015
    assert all(sum(p)==38 and p==tuple(sorted(p,reverse=True)) and min(p)>=1 for p in parts)
    yes = closure(YES,only_merges)
    via = {p for p in parts if any(q in last_no for q in deletions(p))}
    no = closure(NO.keys()|via,only_splits)
    assert not (yes & no)
    assert (yes | no)==parts
    assert (len(yes),len(no))==(18095,7920)
    return yes,no


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    yes,no = classify()
    print("At most 4, more than 4:",len(yes),len(no),flush=True)
    # Locate the first failure edge of any chain crossing from yes to no.
    wrong = set()
    edges = 0
    for p in yes:
        for q in set(unit_moves(p)):
            assert q!=p and dominates(q,p)
            if q in no:
                wrong.add((q,p))
            edges += 1
    t = set(partitions(8,3))
    y = (6,)*5
    x = (7,6,6,6,5)
    z = (7,7,6,5,5)
    assert len(t)==len(wrong)==10
    assert wrong=={(x+r,y+r) for r in t}
    print("Unit moves from feasible partitions, reversals:",edges,len(wrong))
    # Any reversal must pass through a wrong edge. Restrict its two endpoints
    # independently. Then test the definition on the remaining Cartesian product.
    small = {p for p in yes if any(dominates(b,p) for a,b in wrong)}
    large = {q for q in no if any(dominates(q,a) for a,b in wrong)}
    assert small=={y+r for r in t}
    assert large=={a+r for a in (x,z) for r in t}
    pairs = {(q,p) for q in large for p in small if dominates(q,p)}
    assert pairs=={(a+r,y+s) for a in (x,z) for r in t for s in t if dominates(r,s)}
    assert len(pairs)==104
    print("All reversals:",len(pairs),"from",len(small),"to",len(large),"partitions.")
    print("PASS")


if __name__=="__main__":
    main()
