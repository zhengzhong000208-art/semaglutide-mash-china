"""Run the v46 model from public aggregate inputs."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=root/'outputs')
    parser.add_argument('--quick', action='store_true',
                        help='Run deterministic clinical outcomes, persistence and manuscript checks only.')
    args = parser.parse_args()
    env = dict(os.environ, MASH_OUTPUT_DIR=str(args.output.resolve()),
               PYTHONIOENCODING='utf-8')
    if args.quick:
        env['MASH_QUICK'] = '1'
    else:
        env.pop('MASH_QUICK', None)
    steps = ['clinical', 'persistence', 'curves', 'economic_scenarios', 'first_cycle']
    if not args.quick:
        steps += ['psa', 'screen', 'thresholds', 'figures']
    steps += ['verify_release']
    for step in steps:
        print(f'Running {step}', flush=True)
        subprocess.run([sys.executable, '-B', str(root/'src'/f'{step}.py')],
                       cwd=root, env=env, check=True)

if __name__ == '__main__':
    main()
