from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from run import compare, pairs, read


class Comparison(unittest.TestCase):
    def test_same_results(self):
        a = read("case,10,120,abc,0,0")
        b = read("case,10,130,abc,0,0")
        self.assertEqual(list(pairs(a, b)), [('case', 12.0, 13.0)])

    def test_invalid_samples(self):
        for sample in ['', 'a,0,12,x,0,0', 'a,1,0,x,0,0', ',1,10,x,0,0',
                       'a,1,10,,0,0', 'a,1,1,x,-1,0', 'a,1,1,x,0,-1',
                       'a,1,10,x,0,0\na,1,12,x,0,0']:
            with self.assertRaises(ValueError):
                read(sample)

    def test_counted_probe_must_match_timed_probe(self):
        def probe(binary, suite, seed):
            # Both revisions agree, but the allocation probe changed work.
            count = 9 if binary.name == "counted" else 10
            return f"bill-quote,{count},100,{seed},0,0"

        with tempfile.TemporaryDirectory() as temp, patch("run.run", side_effect=probe):
            roots = [Path(temp)/str(j) for j in range(2)]
            with self.assertRaisesRegex(ValueError, "bill-quote"), redirect_stdout(StringIO()):
                compare(roots, "workloads", Path(temp))

    def test_changes(self):
        a = read("case,10,120,abc,0,0")
        for b in ["other,10,120,abc,0,0", "case,10,120,def,0,0", "case,11,120,abc,0,0"]:
            with self.assertRaises(ValueError):
                list(pairs(a, read(b)))


if __name__ == '__main__':
    unittest.main()
