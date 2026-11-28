"""Bounded independent determinant tests and malformed-output rejection."""
import importlib.util
from pathlib import Path
import argparse
import json

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('d5_verify', HERE / 'verify.py')
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)


def tests(text):
    checker.verify(text)  # Positive control: the actual fresh complete output.
    for matrix, expected in [([], 1), ([[1, 2], [3, 4]], -2),
                             ([[1, 2], [2, 4]], 0),
                             ([[0, 1, 0], [1, 0, 0], [0, 0, 1]], -1)]:
        if checker.determinant(matrix) != expected:
            raise RuntimeError('Independent determinant regression failed')
    lines = text.strip().splitlines()
    cases = {
        'missing_summary': '\n'.join(lines[:-1]),
        'false_maximum': text.replace('maximum 64', 'maximum 80'),
        'false_index': text.replace('index 4', 'index 5'),
        'partial_census': text.replace('nodes 5925544', 'nodes 100'),
        'no_witness': lines[-1],
        'duplicate_witness_row': 'det 64 rows 0 0 2 4 5 8 9 36 37 38\n' + lines[-1],
        'wrong_witness_determinant': 'det 48 rows 0 1 2 4 5 8 9 36 37 38\n' + lines[-1],
        'out_of_range_row': 'det 64 rows 0 1 2 4 5 8 9 36 37 40\n' + lines[-1],
        'trailing_output': text + '\nINCOMPLETE\n',
    }
    for name, malformed in cases.items():
        try:
            checker.verify(malformed)
        except ValueError:
            continue
        raise RuntimeError('Malformed output accepted: ' + name)
    return {'status': 'passed', 'independent_determinant_examples': 4,
            'rejected_cases': list(cases)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--search-output', required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(tests(args.search_output.read_text()), indent=2))
