#!/usr/bin/env python3
"""Build and verify the degree-six closure tables on 9 and 10 rows.

python3 experiments/six_resume.py /tmp/queens-six
Use an empty directory to start afresh. Repeating the identical command
resumes at complete files. Needs g++ with __int128, plus Python 3.10+.
"""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess

from six_collect import CLUSTERS, HERE, PRIMES, main as collect


def generate(work, cxx, sanitize):
    flags = ['-std=c++17', '-O2', '-Wall', '-Wextra', '-Wno-unused-function']
    if sanitize:
        flags += ['-fsanitize=signed-integer-overflow,integer-divide-by-zero',
                  '-fno-sanitize-recover=all']
    work.mkdir(parents=True, exist_ok=True)
    stamp = work / 'version'
    v = sha256(repr((cxx, flags, CLUSTERS, PRIMES)).encode())
    for src in ('six_resume.py', 'six_collect.py', 'sub10.cpp', 'sub10_eval.cpp',
                'six_gen.cpp', 'cluster.cpp', 'sym_eval.cpp', 'six_eval.cpp',
                'torsion2.cpp'):
        v.update((HERE / src).read_bytes())
    if stamp.exists() and stamp.read_text() != v.hexdigest():
        raise ValueError("Inputs changed. Use a fresh directory.")
    if not stamp.exists() and any(work.iterdir()):
        raise ValueError("New calculation requires an empty directory.")
    stamp.write_text(v.hexdigest())

    def compile_to(name, p=None):
        dest = work / (name if p is None else name + str(p))
        opts = [] if p is None else [f'-DTQ_FIELD={p}']
        if not dest.exists():
            temp = dest.with_name(dest.name + '.new')
            print('Compiling', dest, flush=True)
            subprocess.run([cxx, *flags, *opts, HERE / (name + '.cpp'), '-o', temp],
                           check=True)
            temp.replace(dest)
        return dest

    def run(name, exe, *args, src=None):
        dest = work / name
        if not dest.exists():
            temp = work / (name + '.partial')
            print('Computing', dest, flush=True)
            with temp.open('wb') as out, (work / (name + '.log')).open('wb') as log:
                with open(src or os.devnull, 'rb') as inp:
                    subprocess.run([exe, *map(str, args)], check=True, stdin=inp,
                                   stdout=out, stderr=log)
            assert temp.stat().st_size > 0
            temp.replace(dest)
        return dest

    for m, cutoff in ((9, 9), (10, 8)):
        catalogue = run(f'n{m}.txt', compile_to('six_gen'), m, 14-m)
        # The low run uses dual solvers for all dimensions <= 5.
        run(f'n{m}.low', compile_to('six_eval'), 0, 10000000, 6, 5, 14-m,
            cutoff, src=catalogue)
        # At top excess process the high dimensions by symmetry, except
        # for the collinear systems of dimension 14.
        run(f'n{m}.high', compile_to('sym_eval'), 0, 10000000, 3, cutoff,
            0, 1, src=catalogue)
        for sizes in CLUSTERS:
            if sum(sizes) == m:
                run('c' + ''.join(map(str, sizes)), compile_to('cluster'), *sizes)
    for p in PRIMES:
        for m in (9, 10):
            name = f'p{p}-{m}'
            catalogue = run(name + '.txt', compile_to('six_gen', p), m, 12-m)
            run(name + '.eval', compile_to('sub10_eval', p), src=catalogue)
            if p == 5:
                check = run(name + '.double', compile_to('torsion2'), src=catalogue)
                expected = {9: '9,5108,13475,33,307480320',
                            10: '10,17222,23259,12,-958003200'}
                assert check.read_text().strip() == expected[m]
    collect(work)
    for name in ('six.csv', 'six_fields.csv'):
        assert (work / name).read_bytes() == (HERE / name).read_bytes(), name
        print('Verified', name)


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('directory', type=Path)
    args.add_argument('--cxx', default=os.environ.get('CXX', 'g++'))
    args.add_argument('--sanitize', action='store_true')
    parsed = args.parse_args()
    generate(parsed.directory.resolve(), parsed.cxx, parsed.sanitize)

