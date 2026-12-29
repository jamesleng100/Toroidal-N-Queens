"""Independent sampling diagnostic for T(n), with an exhaustive suffix.

Build with g++ -O3 -march=native -std=c++17 sample.cpp -o /tmp/tqsample
and use Python 3 with assertions enabled.  Run from experiments/.

  python3 sample.py check /tmp/tqsample
  python3 sample.py run /tmp/tqsample /tmp/trials.csv   # long, restartable
  python3 sample.py report /tmp/trials.csv
  python3 sample.py report samples.csv

Optionally pass orders after the file name in 'run' and 'report'. Each run
appends only missing complete batches. Uniform residual branch selection
gives an unbiased estimator in the independent random bit model. The fixed
seeds make this computation deterministic and reproducible. Standard errors
are empirical Monte Carlo estimates and do not certify the asymptotic.
"""
import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from subprocess import check_output
from sys import argv

from compare import exact, factor

getcontext().prec = 55
# n: (unused rows at exhaustive cutoff, batches, samples per batch).
# The plan is set using timing and variance pilots on separate seeds.
PLAN = {23: (15, 20, 20000), 25: (16, 20, 20000),
        29: (18, 60, 25000), 31: (19, 60, 25000),
        35: (21, 240, 40000), 37: (22, 160, 25000),
        41: (23, 80, 25000), 43: (24, 50, 20000),
        49: (26, 80, 20000)}
HEADER = "n,batch,cut,seed,trials,hits,weight,weight2,max_weight,nodes".split(",")


def seed(n, batch):
    assert 0 <= n <= 63 and 0 <= batch < 100000
    return 5037280210000000 + n*100000 + batch


def evaluate(program, n, batch, cut, m):
    args = [str(program), str(n), str(cut), str(m), str(seed(n, batch))]
    lines = check_output(args, text=True).splitlines()
    end, cnt, nodes = lines[-1].split(",")
    assert end == "END" and int(cnt) == m and int(nodes) >= 0
    total = total_sq = top = 0
    assert len(lines)-1 <= m
    for line in lines[:-1]:
        a, b, suffix = map(int, line.split(","))
        w = ((a << 64) + b)*suffix
        assert 0 < w <= factorial(n) and w % n == 0
        total += w
        total_sq += w*w
        top = max(top, w)
    return (n, batch, cut, seed(n, batch), m, len(lines)-1,
            total, total_sq, top, int(nodes))


def check(program):
    for n, count in sorted(exact().items()):
        if n > 19:
            continue
        full = evaluate(program, n, 0, n-1, 1)
        assert full[6] == count
        print("Exhaustive check", n, count)
    for n in (5, 7, 11, 13, 17):
        for cut in (0, 2, n//2):
            entry = evaluate(program, n, 1000+cut, cut, 25000)
            m, total, total_sq = entry[4], entry[6], entry[7]
            # A loose diagnostic, not used in the estimator.
            variance = (m*total_sq-total**2)/(m-1)
            assert (total - m*exact()[n])**2 <= 49*variance
        print("Randomized branch checks", n, "OK")


def read(path):
    done = {}
    with path.open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        for row in reader:
            values = tuple(map(int, row))
            n, batch, cut, sd, m, hits, total, tot2, top, nodes = values
            c0, batches, samples = PLAN[n]
            assert cut == c0 and m == samples and 0 <= batch < batches
            assert sd == seed(n, batch) and (n, batch) not in done
            assert 0 <= hits <= m and nodes >= m and 0 <= top <= total <= top*hits
            assert top**2 <= tot2 <= top*total and total**2 <= hits*tot2
            done[n, batch] = values
    return done


def run(program, path, orders):
    if not path.exists():
        with path.open("x", newline="") as f:
            csv.writer(f, lineterminator="\n").writerow(HEADER)
    done = read(path)
    for n in orders:
        cut, batches, m = PLAN[n]
        for batch in range(batches):
            if (n, batch) in done:
                continue
            result = evaluate(program, n, batch, cut, m)
            with path.open("a", newline="") as f:
                csv.writer(f, lineterminator="\n").writerow(result)
            done[n, batch] = result
            print(f"{n}: batch {batch+1}/{batches} complete, {result[5]} hits",
                  flush=True)


def report(path, orders):
    done = read(path)
    reference = exact()
    print("n,trials,hits,estimate,SE,ratio,SE_ratio,batch_SE_ratio,exact_ratio,"
          "order1_ratio,order6_ratio,max_trial_fraction,nodes")
    for n in orders:
        _, batches, size = PLAN[n]
        entries = [done[n, b] for b in range(batches)]
        m = batches*size
        hits, total, t2, nodes = (sum(e[i] for e in entries) for i in (5,6,7,9))
        top = max(e[8] for e in entries)
        # First and second moments use unbounded Python integers.
        var_mean = D(m*t2 - total*total) / (m*m*(m-1))
        t2batch = sum(e[6]**2 for e in entries)
        var_batch = D(batches*t2batch - total**2) / (m*m*(batches-1))
        approx = D(n**3*factorial(n)**3)/n**(2*n)*D("-1.5").exp()
        ratio = D(total)/m/approx
        relative_se = var_mean.sqrt()/approx
        batch_se = var_batch.sqrt()/approx
        known = f"{D(reference[n])/approx:.8f}" if n in reference else ""
        a1 = 1+D(2)/n
        correction = sum(F(a, n**i) for i,a in enumerate(factor(n)))
        a6 = D(correction.numerator)/correction.denominator
        print(n, m, hits, f"{D(total)/m:.10E}", f"{var_mean.sqrt():.5E}",
              f"{ratio:.8f}", f"{relative_se:.8f}", f"{batch_se:.8f}", known,
              f"{a1:.8f}", f"{a6:.8f}", f"{D(top)/total:.9f}", nodes, sep=",")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python assertions.")
    action = argv[1]
    if action == "check":
        check(Path(argv[2]).resolve())
    elif action in ("run","report"):
        pos = 3 if action == "run" else 2
        path = Path(argv[pos])
        orders = list(map(int, argv[pos+1:])) or list(PLAN)
        assert len(set(orders)) == len(orders)
        if action == "run":
            run(Path(argv[2]).resolve(), path, orders)
        else:
            report(path, orders)
    else:
        raise SystemExit(__doc__)
