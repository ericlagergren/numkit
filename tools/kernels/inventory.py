"""Export public API signatures from stable rustdoc, including trait implementations."""
import csv
import html
import re
import sys
from pathlib import Path


def collect(directory, features):
    for page in sorted(Path(directory).rglob("struct.*.html")):
        name = page.name.split(".")[1]
        source = page.read_text()
        for method, sig in re.findall(
            r'<section id="method\.([^"]+)"[^>]*>.*?<h4 class="code-header">(.*?)</h4>',
            source, re.S
        ):
            text = " ".join(html.unescape(re.sub(r"<[^>]+>", "", sig)).split())
            if text.startswith("pub "):
                yield features, name, method, "const fn" in text, text


def plain(markup):
    return " ".join(html.unescape(re.sub(r"<[^>]+>", "", markup)).split())


def public(directory, build):
    root = Path(directory)
    for page in sorted(root.rglob("*.html")):
        item = re.fullmatch(r"(struct|trait|enum|type|fn|macro|constant|union)\.(.+)\.html", page.name)
        if not item:
            continue
        source = page.read_text()
        declaration = re.search(r'<pre class="rust item-decl.*?">(.*?)</pre>', source, re.S)
        if not declaration:  # rustdoc also emits redirect pages for re-exports
            continue
        path = "::".join((*page.parent.relative_to(root).parts, item[2]))
        yield build, path, item[1], "", plain(declaration[1])
        # Exclude synthetic auto traits and blanket implementations. A section
        # ends at its own closing tag, not the next available signature.
        source = re.split(r'<h2 id="(?:synthetic-implementations|blanket-implementations)"', source)[0]
        # Match member IDs before consuming a section. Matching the outer
        # main-content section would swallow the first member of every page.
        members = (r'<section id="((?:impl-|(?:method|tymethod|associatedconstant|'
                   r'associatedtype|variant|structfield)\.)[^"]+)"[^>]*>(.*?)</section>')
        for tag, body in re.findall(members, source, re.S):
            kind = "impl" if tag.startswith("impl-") else tag.partition(".")[0]
            signature = re.search(r'<h[34] class="code-header">(.*?)</h[34]>', body, re.S)
            if signature:
                yield build, path, kind, tag, plain(signature[1])
        # Rustdoc also uses span/code instead of section/heading for fields.
        fields = r'<span id="(structfield\.[^"]+)"[^>]*>(.*?)</span>'
        for tag, body in re.findall(fields, source, re.S):
            signature = re.search(r'<code>(.*?)</code>', body, re.S)
            if signature:
                yield build, path, "structfield", tag, plain(signature[1])


def full(directories):
    writer = csv.writer(sys.stdout)
    writer.writerow(["build", "path", "kind", "anchor", "signature"])
    for directory, build in zip(directories, ["core", "alloc", "all", "real"], strict=True):
        rows = list(public(directory, build))
        paths = {r[1] for r in rows}
        required = {"Real"} if build == "real" else {"Bid64", "DecimalArithmetic", "Rounding", "dec"}
        if build in ("alloc", "all"):
            required.update(["Decimal", "Rational"])
        if build == "all":
            required.add("deserialize_exact")
        kinds = {r[2] for r in rows}
        if required - paths or not {"impl", "method"} <= kinds:
            raise ValueError(f"{build}: missing exports {required - paths}, found kinds {kinds}")
        writer.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--full"]:
        full(sys.argv[2:])
        sys.exit(0)
    writer = csv.writer(sys.stdout)
    writer.writerow(["build", "type", "method", "const", "signature"])
    for directory, features in zip(sys.argv[1:], ["core", "alloc"]):
        rows = list(collect(directory, features))
        required = {"Bid128", "Dpd256", "Fixed32", "Scaled96", "Compact64", "Numeric",
                    "Rational256", "ExactDot"}
        if features == "alloc":
            required.update(["Decimal", "Rational"])
        missing = required.difference(r[1] for r in rows)
        if missing:
            raise ValueError(f"missing type pages: {missing}")
        writer.writerows(rows)
