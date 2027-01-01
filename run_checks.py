"""Run the finite checks for the ADMM threshold paper with Python 3.9+."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    ('Proposition 2.1 and Sections 3.1, 3.4: five-cycle examples', 'check_five.py'),
    ('Lemma 3.9 and Proposition 3.11: lower certificate', 'lower_bound.py'),
    ('Lemma 3.9: upper certificate', 'upper_bound.py'),
    ('Lemma 3.10, Proposition 3.11 and Section 5.2: weights and constants',
     'check_direction.py'),
    ('Sections 3-5: algebraic identities', 'algebra.py'),
)


def main():
    if sys.version_info < (3, 9):
        raise SystemExit('Python 3.9 or later is required.')
    if not __debug__:
        raise SystemExit('Run without -O or -OO. Assertions must be enabled.')
    manifest = (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines()
    required = {'certificates/' + name for name in (
        'global_lower.json', 'period4096_states.json', 'support28.json')}
    required.update('verification/' + name for _, name in CHECKS)
    required.update(('verification/bernstein.py', 'run_checks.py'))
    for line in manifest:
        digest, path = line.split('  ', 1)
        if path not in required:
            raise SystemExit('Unexpected or duplicate entry in SHA256SUMS: ' + path)
        required.remove(path)
        if sha256((ROOT / path).read_bytes()).hexdigest() != digest:
            raise SystemExit('Checksum mismatch: ' + path)
    if required:
        raise SystemExit('Missing from SHA256SUMS: ' + ', '.join(sorted(required)))
    print('PASS checksums for all three certificates and seven Python files', flush=True)
    for title, script in CHECKS:
        print('\n' + title, flush=True)
        subprocess.run([sys.executable, '-I', '-S', '-B',
                        str(ROOT / 'verification' / script)], cwd=ROOT, check=True)
    print('\nPASS all finite checks')


if __name__ == '__main__':
    main()
