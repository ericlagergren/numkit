from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from inventory import public
from run import compare, pairs, read


class Inventory(unittest.TestCase):
    def entries(self, name, markup):
        with tempfile.TemporaryDirectory() as temp:
            (Path(temp) / name).write_text(
                '<section id="main-content"><pre class="rust item-decl">item</pre>'
                + markup + '</section>')
            return [row[2:] for row in public(temp, "core") if row[3]]

    def test_first_member_inside_main_content(self):
        for page, tag, signature in [
            ("enum.Rounding.html", "variant.HalfEven", "HalfEven"),
            ("trait.Arithmetic.html", "tymethod.try_neg", "fn try_neg(&amp;self)"),
            ("struct.Bid64.html", "impl-Bid64", "impl Bid64"),
        ]:
            with self.subTest(page=page):
                rows = self.entries(page, f'<section id="{tag}"><h3 class="code-header">'
                                    f'{signature}</h3></section>'
                                    '<h2 id="blanket-implementations"></h2>'
                                    '<section id="impl-Other"><h3 class="code-header">'
                                    'impl Other</h3></section>')
                self.assertEqual([(anchor, sig) for _, anchor, sig in rows],
                                 [(tag, signature.replace("&amp;", "&"))])

    def test_fields_and_methods(self):
        rows = self.entries("struct.Complex.html", """
            <span id="structfield.re" class="structfield section-header">
                <a href="#structfield.re">§</a><code>re: <a href="#">T</a></code></span>
            <span id="structfield.im" class="structfield section-header"><code>im: T</code></span>
            <section id="method.empty"></section>
            <section id="method.conj"><h4 class="code-header">pub fn conj(self)</h4></section>
        """)
        self.assertCountEqual(rows, [
            ("structfield", "structfield.re", "re: T"),
            ("structfield", "structfield.im", "im: T"),
            ("method", "method.conj", "pub fn conj(self)"),
        ])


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

    def test_reused_scratch_cannot_allocate_after_warmup(self):
        def probe(binary, suite, seed):
            calls = int(binary.name == 'counted')
            return f"warm-1024x4,1,100,{seed},{calls},0"

        for suite in ('products', 'reuse'):
            with self.subTest(suite=suite), tempfile.TemporaryDirectory() as temp:
                roots = [Path(temp)/str(j) for j in range(2)]
                with patch("run.run", side_effect=probe), redirect_stdout(StringIO()):
                    with self.assertRaisesRegex(ValueError, "allocated"):
                        compare(roots, suite, Path(temp))

    def test_changes(self):
        a = read("case,10,120,abc,0,0")
        for b in ["other,10,120,abc,0,0", "case,10,120,def,0,0", "case,11,120,abc,0,0"]:
            with self.assertRaises(ValueError):
                list(pairs(a, read(b)))


if __name__ == '__main__':
    unittest.main()
