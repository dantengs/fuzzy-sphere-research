"""Minimal Mathematica-subset parser for autoboot AutoEqu files.

Produces Python objects: list, dict-like Rule tuples, ('call', head, args), str, sympy numbers/expressions.
F[a,b,c,d] -> sympy Symbol 'F|abcd', H -> 'H|abcd', Fp[a,b,c,d,x] -> 'Fp|abcd|x', Hp likewise.
"""
import re
import sympy as sp

TOK = re.compile(r'\s*(?:(\\\[Beta\])|("[^"]*")|(\d+\.\d*|\d+)|([A-Za-z$][A-Za-z0-9$]*)|(->|[{}\[\],+\-*/^()]))')


def tokenize(s):
    pos, out = 0, []
    s = s.strip()
    while pos < len(s):
        m = TOK.match(s, pos)
        if not m:
            raise ValueError(f"bad char at {pos}: {s[pos:pos+30]!r}")
        pos = m.end()
        beta, string, num, ident, punct = m.groups()
        if beta: out.append(('id', 'Beta'))
        elif string is not None: out.append(('str', string[1:-1]))
        elif num: out.append(('num', num))
        elif ident: out.append(('id', ident))
        else: out.append(('p', punct))
    return out


class P:
    def __init__(self, toks):
        self.t, self.i = toks, 0

    def peek(self):
        return self.t[self.i] if self.i < len(self.t) else (None, None)

    def eat(self, v=None):
        tok = self.t[self.i]
        if v is not None and tok[1] != v:
            raise ValueError(f"expected {v} got {tok} at {self.i}")
        self.i += 1
        return tok

    def parse(self):
        return self.rule()

    def rule(self):
        lhs = self.expr()
        if self.peek() == ('p', '->'):
            self.eat('->')
            rhs = self.rule()
            return ('rule', lhs, rhs)
        return lhs

    def expr(self):
        # additive
        neg = False
        if self.peek() == ('p', '-'):
            self.eat('-'); neg = True
        v = self.term()
        if neg: v = mul(-1, v)
        while self.peek() in (('p', '+'), ('p', '-')):
            op = self.eat()[1]
            r = self.term()
            v = add(v, r if op == '+' else mul(-1, r))
        return v

    def term(self):
        v = self.factor()
        while True:
            pk = self.peek()
            if pk in (('p', '*'), ('p', '/')):
                op = self.eat()[1]
                r = self.factor()
                v = mul(v, r) if op == '*' else mul(v, sp.Integer(1) / r)
            elif pk[0] in ('num', 'id') or pk == ('p', '(') :
                # implicit multiplication (rare)
                r = self.factor(); v = mul(v, r)
            else:
                return v

    def factor(self):
        b = self.atom()
        if self.peek() == ('p', '^'):
            self.eat('^'); e = self.factor(); return sp.Pow(b, e)
        return b

    def atom(self):
        k, v = self.peek()
        if k == 'num':
            self.eat(); return sp.Rational(v) if '.' not in v else sp.Float(v)
        if k == 'str':
            self.eat(); return v
        if (k, v) == ('p', '('):
            self.eat('('); e = self.expr(); self.eat(')'); return e
        if (k, v) == ('p', '{'):
            self.eat('{'); items = []
            if self.peek() != ('p', '}'):
                items.append(self.rule())
                while self.peek() == ('p', ','):
                    self.eat(','); items.append(self.rule())
            self.eat('}'); return items
        if k == 'id':
            self.eat(); head = v; obj = None
            while self.peek() == ('p', '['):
                self.eat('['); args = []
                if self.peek() != ('p', ']'):
                    args.append(self.rule())
                    while self.peek() == ('p', ','):
                        self.eat(','); args.append(self.rule())
                self.eat(']')
                obj = call(head if obj is None else obj, args)
            if obj is None:
                return sp.Symbol('ID|' + head)
            return obj
        if (k, v) == ('p', '-'):
            self.eat('-'); return mul(-1, self.factor())
        raise ValueError(f"unexpected {k,v} at {self.i}")


def call(head, args):
    if head == 'Sqrt':
        return sp.sqrt(args[0])
    if head in ('F', 'H'):
        return sp.Symbol(f"{head}|{''.join(args)}")
    if head in ('Fp', 'Hp'):
        return sp.Symbol(f"{head}|{''.join(args[:4])}|{args[4]}")
    return ('call', head, tuple(args))


def mul(a, b):
    return sp.Mul(a, b)


def add(a, b):
    return sp.Add(a, b)


def load(path):
    s = open(path).read().replace('\r', '')
    return P(tokenize(s)).parse()


def to_dict(rules):
    return {r[1]: r[2] for r in rules}
