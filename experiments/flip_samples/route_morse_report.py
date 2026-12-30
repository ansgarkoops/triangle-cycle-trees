# route_morse_report.py  version 1.0  (2026-12-28): summarises route_morse_<n>.json
import json, sys
def q(xs, p):
    xs = sorted(xs); return xs[min(len(xs)-1, int(p*len(xs)))]
for n in sys.argv[1:]:
    R = [x for x in json.load(open('route_morse_%s.json' % n)) if x['true'] > 0]
    print('n =', n, ' pairs', len(R))
    for key in ('fixed', 'pass_', 'best'):
        s = [x[key]/x['true'] for x in R]
        print('  %-6s stretch mean %.3f  median %.3f  p90 %.3f  p99 %.3f  max %.2f  exact %.1f%%' % (
            key, sum(s)/len(s), q(s,.5), q(s,.9), q(s,.99), max(s), 100*sum(x[key]==x['true'] for x in R)/len(R)))
    sib = [x for x in R if x['sib']]; same = [x for x in R if not x['sib']]
    hp = [x for x in sib if x['haspass']]; re = [x for x in hp if x['reach']]
    print('  sibling-pocket pairs %.1f%%; of these share a pass %.1f%%; pass reachable by descent from both %.1f%%' % (
        100*len(sib)/len(R), 100*len(hp)/max(1,len(sib)), 100*len(re)/max(1,len(sib))))
    print('  sibling pairs: shortest path = lower bound %.1f%%' % (100*sum(x['true']==x['lb'] for x in sib)/max(1,len(sib))))
    print('  pass route changed the answer in %.1f%% of all pairs' % (100*sum(x['pass_']<x['fixed'] for x in R)/len(R)))
    # test 2
    for name, grp in (('all', R), ('sibling', sib), ('same TC/ancestor', same)):
        hi = [x for x in grp if x['high']]
        print('  %-17s over high ground %.1f%%' % (name, 100*len(hi)/max(1,len(grp))))
    for key in ('fixed', 'best'):
        s = sorted(R, key=lambda x: -x[key]/x['true'])
        top = s[:max(1, len(s)//100)]
        print('  worst 1%% by %-5s: over high ground %.1f%%, sibling %.1f%%, mean stretch %.2f' % (
            key, 100*sum(x['high'] for x in top)/len(top), 100*sum(x['sib'] for x in top)/len(top),
            sum(x[key]/x['true'] for x in top)/len(top)))
        # error split: stretch among high vs not
        for flag in (True, False):
            g = [x[key]/x['true'] for x in R if x['high'] == flag]
            print('     %-5s high=%-5s mean %.3f p99 %.3f' % (key, flag, sum(g)/len(g), q(g,.99)))
