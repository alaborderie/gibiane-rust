"""Writing of a case: its lines and its references."""

EXACT = 1e-9


def num(x):
    s = repr(float(x))
    return (s.replace("e", ".e") if "e" in s and "." not in s else s).upper()


def prog(values):
    """A LISTREEL, cut in lines the language can read."""
    words = [num(v) for v in values]
    rows = [" ".join(words[i:i + 5]) for i in range(0, len(words), 5)]
    return "('PROG' " + "\n ".join(rows) + ")"


class Case:
    def __init__(self, *lines):
        self.lines, self.refs = list(lines), {}

    def add(self, *lines):
        self.lines += lines
        return self

    def out(self, name, expr, value, formula, scale, unit, tol=EXACT):
        """`tol` is relative to the value and to `scale`."""
        self.add(f"V_{name} = {expr} ;", f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V_{name}) ;")
        self.refs[name] = {"value": value, "unit": unit, "formula": formula, "rtol": tol, "atol": tol * abs(scale)}
        return self
