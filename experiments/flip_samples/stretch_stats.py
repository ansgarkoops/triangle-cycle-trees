# stretch_stats.py  version 1.0
import json, sys
for n in sys.argv[1:]:
    d = json.load(open('route_morse_%s.json' % n))
    for key in ('fixed', 'best'):
        s = sorted(r[key] / r['true'] for r in d if r['true'] > 0)
        q = lambda p: s[min(len(s) - 1, int(p * len(s)))]
        ex = sum(abs(x - 1) < 1e-12 for x in s) / len(s)
        print(n, key, 'pairs', len(s), 'graphs', len({r['g'] for r in d}), 'median %.2f p90 %.2f p99 %.2f worst %.2f exact %.0f%% mean %.3f'
              % (q(.5), q(.9), q(.99), s[-1], 100 * ex, sum(s) / len(s)))
