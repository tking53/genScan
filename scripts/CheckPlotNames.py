#!/usr/bin/env python3
"""Histogram name collisions in genScan, read from the source at build time.

Every RegisterPlot call in the scanned directories is found, its name worked out (a literal, a
concatenation with std::to_string, a string variable built before the call, fmt::format), and
assigned to the class that registers it. Names that can be equal are then reported :

  errors (exit 1, the build stops)
    - the same name twice in one processor
    - the same name in a processor and a sub-processor it holds (they always run together)
    - a name that one of the plots every scan has already uses (PlotRegistry::Initialize)
  warnings
    - the same name in two processors that are not run together by construction ; they collide
      only if both are in one config
    - names that may be equal through a part that could not be worked out (shown as *)
    - characters ROOT files and GenViewer handle badly in a name (/ ; space)

Names that come only from a config (SubAnalyzer, WaveformAnalyzer) are counted as not checked,
--verbose lists them. --list prints every name and who registers it.

Numbers : std::to_string(x) is a whole number without leading zeros. When x is the counter of a
for loop with literal bounds (plus or minus a literal), it is those exact numbers ; with a literal
start and a bound the source doesn't fix (a member, a size), it is the numbers from the start up,
and a collision that needs the loop to go that far is a warning naming the count it needs, not an
error. A part that is not worked out matches anything, *.
"""

import argparse
import os
import re
import sys
from collections import defaultdict

EXTENSIONS = ('.cpp', '.hpp', '.cxx', '.hxx', '.cc', '.h')
GLOBAL_OWNERS = ('PlotRegistry', 'ProcessorList')
CONTROL = ('if', 'for', 'while', 'switch', 'catch', 'else', 'do', 'try', 'return')
MAX_EXACT = 4096
MAX_LOOP = 256


# ---------------------------------------------------------------- reading the source

def Blank(text):
	"""text without comments, and a copy without string contents too, both the same length"""
	out = []
	code = []
	i = 0
	n = len(text)
	while i < n:
		c = text[i]
		if c == '/' and i + 1 < n and text[i + 1] == '/':
			j = text.find('\n', i)
			j = n if j < 0 else j
			out.append(' ' * (j - i))
			code.append(' ' * (j - i))
			i = j
		elif c == '/' and i + 1 < n and text[i + 1] == '*':
			j = text.find('*/', i + 2)
			j = n if j < 0 else j + 2
			piece = re.sub(r'[^\n]', ' ', text[i:j])
			out.append(piece)
			code.append(piece)
			i = j
		elif c == 'R' and i + 1 < n and text[i + 1] == '"' and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == '_')):
			k = text.find('(', i + 2)
			delim = text[i + 2:k]
			j = text.find(')' + delim + '"', k)
			j = n if j < 0 else j + len(delim) + 2
			out.append(text[i:j])
			code.append('R"' + re.sub(r'[^\n]', ' ', text[i + 2:j - 1]) + '"')
			i = j
		elif c == '"' or c == "'":
			j = i + 1
			while j < n and text[j] != c and text[j] != '\n':
				j += 2 if text[j] == '\\' else 1
			j = min(j + 1, n)
			out.append(text[i:j])
			code.append(c + ' ' * (j - i - 2) + c if j - i >= 2 else text[i:j])
			i = j
		else:
			out.append(c)
			code.append(c)
			i += 1
	return ''.join(out), ''.join(code)


def Matching(code, i):
	"""the index of the bracket closing the one at i"""
	pairs = {'(': ')', '{': '}', '[': ']'}
	opening = code[i]
	closing = pairs[opening]
	depth = 0
	for j in range(i, len(code)):
		if code[j] == opening:
			depth += 1
		elif code[j] == closing:
			depth -= 1
			if depth == 0:
				return j
	return len(code) - 1


def SplitTop(text, code, sep):
	"""text split at sep outside brackets and strings ; code is text with strings blanked"""
	parts = []
	depth = 0
	start = 0
	for i, c in enumerate(code):
		if c in '([{':
			depth += 1
		elif c in ')]}':
			depth -= 1
		elif c == sep and depth == 0:
			parts.append((text[start:i], code[start:i]))
			start = i + 1
	parts.append((text[start:], code[start:]))
	return parts


class Span:
	def __init__(self, start, end, cls, func, header):
		self.start = start
		self.end = end
		self.cls = cls
		self.func = func
		self.header = header


def Spans(code):
	"""every {} block with the class and function it belongs to"""
	spans = []
	stack = []
	last = 0
	for i, c in enumerate(code):
		if c == '{':
			header = code[last:i]
			cls = None
			func = None
			m = re.search(r'\b(class|struct)\s+(\w+)[^;()]*$', header)
			q = re.search(r'(\w+)\s*::\s*(~?\w+)\s*\([^{};]*$', header)
			f = re.search(r'\b(\w+)\s*\([^{};]*\)\s*(const|override|noexcept|final|\s)*(->[^{};]*)?$', header)
			if m and '(' not in header[m.start():]:
				cls = m.group(2)
			elif q and q.group(2) not in CONTROL:
				cls = q.group(1)
				func = q.group(2)
			elif f and f.group(1) not in CONTROL and not re.search(r'\]\s*\([^()]*\)\s*(mutable|\s)*(->[^{};]*)?$', header):
				func = f.group(1)
			stack.append((i, cls, func, header))
			last = i + 1
		elif c == '}':
			if stack:
				start, cls, func, header = stack.pop()
				spans.append(Span(start, i, cls, func, header))
			last = i + 1
		elif c == ';':
			last = i + 1
	return spans


# ---------------------------------------------------------------- names

class Name:
	"""a name as parts : ('lit', s), ('set', [s, ...]), ('num', lo, bound, shift, expr) or ('any', why)

	num : a whole number from lo up ; when it comes from a loop counter running to bound (text),
	the number is counter + shift"""

	def __init__(self, parts):
		merged = []
		for p in parts:
			if p[0] == 'lit' and merged and merged[-1][0] == 'lit':
				merged[-1] = ('lit', merged[-1][1] + p[1])
			elif p[0] == 'lit' and p[1] == '':
				continue
			else:
				merged.append(p)
		self.parts = merged

	def Exact(self):
		"""every name it can be, or None when that is not a short list"""
		names = ['']
		for p in self.parts:
			if p[0] == 'lit':
				names = [x + p[1] for x in names]
			elif p[0] == 'set':
				if len(names) * len(p[1]) > MAX_EXACT:
					return None
				names = [x + v for x in names for v in p[1]]
			else:
				return None
		return names

	def Unknown(self):
		return all(p[0] == 'any' for p in self.parts)

	def Wild(self):
		return any(p[0] == 'any' for p in self.parts)

	def Why(self):
		return [p[1] for p in self.parts if p[0] == 'any']

	def Tokens(self):
		"""one token per character, or a repeated class : ('c', ch), ('d+',), ('.+',)"""
		tokens = []
		for p in self.parts:
			if p[0] == 'lit':
				tokens += [('c', ch) for ch in p[1]]
			elif p[0] == 'set':
				tokens.append(('d+',) if all(v.isdigit() for v in p[1]) else ('.+',))
			elif p[0] == 'num':
				tokens.append(('d+',))
			else:
				tokens.append(('.+',))
		return tokens

	def Regex(self):
		"""a regex with a group per number part, and the number parts in order"""
		out = ''
		nums = []
		for p in self.parts:
			if p[0] == 'lit':
				out += re.escape(p[1])
			elif p[0] == 'set':
				out += '(?:' + '|'.join(re.escape(v) for v in p[1]) + ')'
			elif p[0] == 'num':
				out += '(0|[1-9][0-9]*)'
				nums.append(p)
			else:
				out += '.+'
		return re.compile(out + r'\Z'), nums

	def Text(self):
		out = ''
		for p in self.parts:
			if p[0] == 'lit':
				out += p[1]
			elif p[0] == 'set':
				out += '{' + (p[1][0] + '..' + p[1][-1] if len(p[1]) > 3 else ','.join(p[1])) + '}'
			elif p[0] == 'num':
				out += '[0-9]+' if p[1] == 0 else '[{}+]'.format(p[1])
			else:
				out += '*'
		return out


def Unquote(literal):
	body = literal[1:-1]
	return re.sub(r'\\(.)', lambda m: {'n': '\n', 't': '\t'}.get(m.group(1), m.group(1)), body)


class Resolver:
	def __init__(self, text, code, spans):
		self.text = text
		self.code = code
		self.spans = spans

	def Function(self, pos):
		best = None
		for s in self.spans:
			if s.start < pos < s.end and s.func is not None:
				if best is None or s.start > best.start:
					best = s
		return best

	def Loop(self, var, pos, fstart):
		"""(start, end or None, bound text) of the for loop counting var that pos is in, or None"""
		pattern = re.compile(r'\bfor\s*\(\s*[\w:<>\s]*?\b' + re.escape(var) + r'\s*=\s*(\d+)\s*;\s*' + re.escape(var) + r'\s*(<=|<)\s*([^;]+?)\s*;')
		found = None
		for m in pattern.finditer(self.code, fstart, pos):
			close = Matching(self.code, self.code.index('(', m.start()))
			k = close + 1
			while k < len(self.code) and self.code[k].isspace():
				k += 1
			end = Matching(self.code, k) if k < len(self.code) and self.code[k] == '{' else self.code.find(';', k)
			if close < pos <= end:
				found = m
		if found is None:
			return None
		lo, op, bound = int(found.group(1)), found.group(2), ' '.join(found.group(3).split())
		if re.fullmatch(r'\d+', bound):
			hi = int(bound) + (1 if op == '<=' else 0)
			return (lo, hi, bound)
		return (lo, None, bound if op == '<' else bound + ' + 1')

	def Number(self, expr, pos, fstart):
		e = ' '.join(expr.split())
		if re.fullmatch(r'\d+', e):
			return ('lit', str(int(e)))
		core = r'(?:static_cast\s*<\s*[\w:\s]+>\s*\(\s*(\w+)\s*\)|(\w+))'
		m = re.fullmatch(r'(?:(\d+)\s*\+\s*)?' + core + r'(?:\s*([+-])\s*(\d+))?', e)
		if m:
			var = m.group(2) or m.group(3)
			shift = int(m.group(1) or 0) + int(m.group(5) or 0) * (-1 if m.group(4) == '-' else 1)
			loop = self.Loop(var, pos, fstart) if not var.isdigit() else None
			if loop is not None:
				lo, hi, bound = loop
				if hi is not None and hi - lo <= MAX_LOOP:
					return ('set', [str(v + shift) for v in range(lo, hi)]) if hi > lo else ('any', e)
				return ('num', max(0, lo + shift), bound, shift, var)
		return ('num', 0, None, 0, e)

	def Variable(self, var, pos, fstart, depth):
		"""a string variable built in the function before pos : the last = and the += after it"""
		pattern = re.compile(r'(?<![\w.>:])' + re.escape(var) + r'\s*(\+?=)(?!=)')
		steps = []
		for m in pattern.finditer(self.code, fstart, pos):
			end = self.code.find(';', m.end())
			if end < 0 or end > pos:
				continue
			steps.append((m.group(1), m.end(), end))
		start = None
		for k in range(len(steps) - 1, -1, -1):
			if steps[k][0] == '=':
				start = k
				break
		if start is None:
			return None
		parts = []
		for op, a, b in steps[start:]:
			parts += self.Parts(self.text[a:b], self.code[a:b], a, fstart, depth + 1).parts
		return Name(parts)

	def Parts(self, text, code, pos, fstart, depth=0):
		if depth > 6:
			return Name([('any', 'too deep')])
		# whitespace and wrappers off
		lead = len(text) - len(text.lstrip())
		text, code = text.strip(), code.strip()
		pos += lead
		while text.startswith('(') and Matching(code, 0) == len(code) - 1:
			text, code, pos = text[1:-1].strip(), code[1:-1].strip(), pos + 1
		for suffix in ('.c_str()', '.data()'):
			if text.endswith(suffix):
				text, code = text[:-len(suffix)].rstrip(), code[:-len(suffix)].rstrip()
		parts = []
		offset = 0
		for t, c in SplitTop(text, code, '+'):
			tpos = pos + offset + (len(t) - len(t.lstrip()))
			offset += len(t) + 1
			ts, cs = t.strip(), c.strip()
			if not ts:
				continue
			lits = re.fullmatch(r'(\s*"(?:[^"\\]|\\.)*"\s*)+', ts)
			if lits:
				parts.append(('lit', ''.join(Unquote(x) for x in re.findall(r'"(?:[^"\\]|\\.)*"', ts))))
				continue
			m = re.fullmatch(r'std::string\s*\((.*)\)', ts, re.S)
			if m and ',' not in cs[len('std::string('):-1]:
				inner = cs.index('(') + 1
				parts += self.Parts(ts[inner:-1], cs[inner:-1], tpos + inner, fstart, depth + 1).parts
				continue
			m = re.fullmatch(r'std::to_string\s*\((.*)\)', ts, re.S)
			if m:
				parts.append(self.Number(m.group(1), tpos, fstart))
				continue
			m = re.fullmatch(r'(?:fmt|std)::format\s*\((.*)\)', ts, re.S)
			if m:
				inner = cs.index('(') + 1
				args = SplitTop(ts[inner:-1], cs[inner:-1], ',')
				fmtlit = args[0][0].strip()
				if re.fullmatch(r'"(?:[^"\\]|\\.)*"', fmtlit):
					pieces = re.split(r'(\{[^{}]*\})', Unquote(fmtlit))
					k = 1
					for piece in pieces:
						if piece.startswith('{') and piece.endswith('}'):
							arg = args[k][0].strip() if k < len(args) else ''
							k += 1
							number = self.Number(arg, tpos, fstart)
							if number[0] != 'num':
								parts.append(number)
							elif re.fullmatch(r'"(?:[^"\\]|\\.)*"', arg):
								parts.append(('lit', Unquote(arg)))
							elif re.fullmatch(r'\w+', arg):
								v = self.Variable(arg, tpos, fstart, depth)
								parts += v.parts if v is not None else [('any', arg)]
							else:
								parts.append(('any', arg))
						else:
							parts.append(('lit', piece.replace('{{', '{').replace('}}', '}')))
					continue
				parts.append(('any', ts))
				continue
			if re.fullmatch(r'\w+', ts):
				v = self.Variable(ts, tpos, fstart, depth)
				parts += v.parts if v is not None else [('any', ts)]
				continue
			parts.append(('any', ts))
		return Name(parts)


# ---------------------------------------------------------------- the registrations

class Registration:
	def __init__(self, path, line, owner, func, name, expr):
		self.path = path
		self.line = line
		self.owner = owner
		self.func = func
		self.name = name
		self.expr = expr
		self.exact = name.Exact()

	def Where(self):
		return self.path + ':' + str(self.line)


CALL = re.compile(r'\bRegisterPlot\s*(?:<(?:[^<>]|<[^<>]*>)*>)?\s*\(')


def Owner(spans, pos, fallback):
	cls = None
	func = None
	best_cls = -1
	best_func = -1
	for s in spans:
		if s.start < pos < s.end:
			if s.cls is not None and s.start > best_cls:
				cls, best_cls = s.cls, s.start
			if s.func is not None and s.start > best_func:
				func, best_func = s.func, s.start
	return (cls or fallback), func


def Scan(path, shown):
	with open(path, 'r', errors='replace') as f:
		raw = f.read()
	text, code = Blank(raw)
	if 'RegisterPlot' not in code:
		return [], text, code
	spans = Spans(code)
	resolver = Resolver(text, code, spans)
	stem = os.path.splitext(os.path.basename(path))[0]
	found = []
	for m in CALL.finditer(code):
		openp = m.end() - 1
		closep = Matching(code, openp)
		args = SplitTop(text[openp + 1:closep], code[openp + 1:closep], ',')
		first, firstcode = args[0]
		if re.match(r'\s*(const\s+)?(std::)?string\b', first) or not first.strip():
			continue  # a declaration of RegisterPlot itself
		owner, func = Owner(spans, m.start(), stem)
		if func == 'RegisterPlot':
			continue  # an overload passing its name on
		span = resolver.Function(m.start())
		fstart = span.start if span else 0
		name = resolver.Parts(first, firstcode, openp + 1, fstart)
		line = text.count('\n', 0, m.start()) + 1
		found.append(Registration(shown, line, owner, func, name, ' '.join(first.split())))
	return found, text, code


def Files(top, dirs, exclude):
	out = []
	for d in dirs:
		base = os.path.join(top, d)
		if os.path.isfile(base):
			out.append(base)
			continue
		for root, subdirs, files in os.walk(base):
			subdirs[:] = sorted(s for s in subdirs if s not in exclude and not s.startswith('.'))
			for f in sorted(files):
				if f.endswith(EXTENSIONS):
					out.append(os.path.join(root, f))
	return out


# ---------------------------------------------------------------- who runs with whom

def Relations(top, files, texts, factory):
	"""the top level classes, the classes each one holds or derives from"""
	toplevel = []
	fpath = os.path.join(top, factory)
	if os.path.exists(fpath):
		with open(fpath, 'r', errors='replace') as f:
			_, code = Blank(f.read())
		with open(fpath, 'r', errors='replace') as f:
			text, _ = Blank(f.read())
		toplevel = list(dict.fromkeys(re.findall(r'std::make_(?:shared|unique)\s*<\s*(\w+)\s*>', text)))
	holds = defaultdict(set)
	bases = defaultdict(set)
	for path in files:
		if os.path.abspath(path) == os.path.abspath(fpath):
			continue
		text = texts[path]
		stem = os.path.splitext(os.path.basename(path))[0]
		for m in re.finditer(r'\b(?:class|struct)\s+(\w+)\s*(?:final\s*)?:\s*([^{;]+)\{', text):
			for b in re.findall(r'(?:public|protected|private)?\s*([\w:]+)', m.group(2)):
				b = b.split('::')[-1]
				if b and b not in ('public', 'protected', 'private', 'virtual'):
					bases[m.group(1)].add(b)
		for m in re.finditer(r'std::(?:shared|unique)_ptr\s*<\s*(\w+)\s*>|std::make_(?:shared|unique)\s*<\s*(\w+)\s*>', text):
			held = m.group(1) or m.group(2)
			if held != stem:
				holds[stem].add(held)
	return toplevel, holds, bases


def Closure(cls, holds, bases):
	seen = set()
	todo = [cls]
	while todo:
		c = todo.pop()
		if c in seen:
			continue
		seen.add(c)
		todo += list(holds.get(c, ())) + list(bases.get(c, ()))
	return seen


# ---------------------------------------------------------------- overlaps

def Common(a, b):
	"""a character both tokens take, or None ; nz is a digit 1-9"""
	if a[0] == 'nz' or b[0] == 'nz':
		o = b if a[0] == 'nz' else a
		if o[0] == 'c':
			return o[1] if o[1] in '123456789' else None
		return '1'
	if a[0] == 'c' and b[0] == 'c':
		return a[1] if a[1] == b[1] else None
	if a[0] == 'c':
		a, b = b, a
	if b[0] == 'c':
		if a[0] == '.+':
			return b[1]
		return b[1] if b[1].isdigit() else None
	if a[0] == 'd+' or b[0] == 'd+':
		return '0'
	return 'x'


def Overlap(x, y):
	"""a name both patterns can give, or None"""
	tx, ty = x.Tokens(), y.Tokens()

	def closure(tokens, state):
		i, loop = state
		out = {state}
		if loop:
			out.add((i + 1, False))
		return out

	def moves(tokens, state):
		i, loop = state
		if loop:
			return [(tokens[i], (i, True))]
		if i < len(tokens):
			t = tokens[i]
			if t[0] == 'c':
				return [(t, (i + 1, False))]
			if t[0] == 'd+':
				# a number has no leading zero : 0 alone, or 1-9 then any digits
				return [(('c', '0'), (i + 1, False)), (('nz',), (i, True))]
			return [(t, (i, True))]
		return []

	def accept(tokens, state):
		return state == (len(tokens), False)

	start = [(sx, sy) for sx in closure(tx, (0, False)) for sy in closure(ty, (0, False))]
	seen = {}
	queue = []
	for s in start:
		seen[s] = ''
		queue.append(s)
	k = 0
	while k < len(queue):
		sx, sy = queue[k]
		k += 1
		word = seen[(sx, sy)]
		if accept(tx, sx) and accept(ty, sy):
			return word
		for a, nx in moves(tx, sx):
			for b, ny in moves(ty, sy):
				ch = Common(a, b)
				if ch is None:
					continue
				for cx in closure(tx, nx):
					for cy in closure(ty, ny):
						if (cx, cy) not in seen:
							seen[(cx, cy)] = word + ch
							queue.append((cx, cy))
	return None


def Same(r1, r2):
	"""(a name both registrations can give, the condition for it or None when certain), or None"""
	if r1.exact is not None and r2.exact is not None:
		common = set(r1.exact) & set(r2.exact)
		return (sorted(common)[0], None) if common else None
	if r1.exact is not None or r2.exact is not None:
		ex, pat = (r1, r2) if r1.exact is not None else (r2, r1)
		rx, nums = pat.name.Regex()
		for n in sorted(ex.exact):
			m = rx.match(n)
			if not m:
				continue
			conditions = []
			fits = True
			for value, p in zip(m.groups(), nums):
				v = int(value)
				if v < p[1]:
					fits = False
					break
				if p[2] is not None:
					conditions.append('{} > {}'.format(p[2], v - p[3]))
				else:
					conditions.append('{} = {}'.format(p[4], v - p[3]))
			if fits:
				return n, ' and '.join(conditions)
		return None
	n = Overlap(r1.name, r2.name)
	if n is None:
		return None
	# the counts that give it, from the example name : the largest count each bound needs
	needs = {}
	others = []
	for r in (r1, r2):
		rx, nums = r.name.Regex()
		m = rx.match(n)
		if m:
			for value, p in zip(m.groups(), nums):
				if p[2] is not None:
					needs[p[2]] = max(needs.get(p[2], -1), int(value) - p[3])
				else:
					c = '{} = {}'.format(p[4], int(value) - p[3])
					if c not in others:
						others.append(c)
	conditions = ['{} > {}'.format(b, v) for b, v in needs.items()] + others
	return n, ' and '.join(conditions) or 'the counts allow it'


# ---------------------------------------------------------------- the check

def Check(top, dirs, exclude, factory, verbose=False, listing=False, out=sys.stdout, err=sys.stderr):
	files = Files(top, dirs, exclude)
	regs = []
	texts = {}
	for path in files:
		shown = os.path.relpath(path, top)
		found, text, code = Scan(path, shown)
		texts[path] = text
		regs += found
	toplevel, holds, bases = Relations(top, files, texts, factory)

	runsets = {t: Closure(t, holds, bases) for t in toplevel}

	def relation(a, b):
		if a == b:
			return 'same', a
		if a in GLOBAL_OWNERS or b in GLOBAL_OWNERS:
			return 'global', None
		for t in toplevel:
			if a in runsets[t] and b in runsets[t]:
				return 'together', t
		return 'cross', None

	unknown = [r for r in regs if r.name.Unknown()]
	known = [r for r in regs if not r.name.Unknown()]
	errors = []
	warnings = []

	for r in known:
		for p in r.name.parts:
			if p[0] == 'lit' and re.search(r'[/; ]', p[1]):
				warnings.append('{} : the name {} of {} has / ; or a space, which ROOT files and GenViewer handle badly'.format(r.Where(), r.name.Text(), r.owner))
				break

	# exact names first, through a table, then everything with a pattern against the rest
	table = defaultdict(list)
	patterned = []
	for idx, r in enumerate(known):
		if r.exact is not None:
			for n in set(r.exact):
				table[n].append(idx)
		else:
			patterned.append(idx)
	pairs = {}
	for n, idxs in table.items():
		for a in range(len(idxs)):
			for b in range(a + 1, len(idxs)):
				key = (idxs[a], idxs[b])
				if key not in pairs:
					pairs[key] = (n, None)
	for i in patterned:
		for j in range(len(known)):
			if j == i or (j in patterned and j < i):
				continue
			key = (min(i, j), max(i, j))
			if key in pairs:
				continue
			found = Same(known[i], known[j])
			if found is not None:
				pairs[key] = found

	quiet = []
	for (i, j), (n, condition) in sorted(pairs.items()):
		a, b = known[i], known[j]
		kind, holder = relation(a.owner, b.owner)
		wild = a.name.Wild() or b.name.Wild()
		names = '{} ({}) and {} ({})'.format(a.name.Text(), a.Where(), b.name.Text(), b.Where())
		if kind == 'same':
			text = '{} : {} registered twice, {}'.format(a.owner, n, names)
			fix = 'rename one'
		elif kind == 'global':
			g, o = (a, b) if a.owner in GLOBAL_OWNERS else (b, a)
			text = '{} registers {}, which every scan has already ({}), {}'.format(o.owner, n, g.owner, names)
			fix = 'rename it'
		elif kind == 'together':
			text = '{} and {} both register {}, and {} runs them together, {}'.format(a.owner, b.owner, n, holder, names)
			fix = 'rename one'
		else:
			text = '{} and {} both register {}, {} ; they collide only if both are in one config'.format(a.owner, b.owner, n, names)
			fix = None
		if wild:
			text = 'may be equal through a part not worked out (*) : ' + text
		elif condition:
			text = 'equal if ' + condition + ' : ' + text
		if kind == 'cross' and (wild or condition):
			quiet.append(text)
		elif kind == 'cross' or wild or condition:
			warnings.append(text)
		else:
			errors.append(text + ' : ' + fix)

	if listing:
		for r in sorted(regs, key=lambda r: (r.owner, r.path, r.line)):
			print('{:<38} {:<40} {}'.format(r.owner, r.name.Text(), r.Where()), file=out)

	for w in warnings:
		print('warning : ' + w, file=err)
	for e in errors:
		print('error : ' + e, file=err)
	owners = len(set(r.owner for r in regs))
	print('CheckPlotNames : {} plot registrations by {} classes, {} errors, {} warnings, {} names from a config not checked{}'.format(
		len(regs), owners, len(errors), len(warnings), len(unknown), '' if verbose or not unknown else ' (--verbose lists them)'), file=out)
	if quiet and not verbose:
		print('  {} more names of two processors can be equal only for some counts or unknown parts (--verbose lists them)'.format(len(quiet)), file=out)
	if verbose:
		for q in quiet:
			print('  possible : ' + q, file=out)
		for r in unknown:
			print('  not checked : {} {} ({})'.format(r.Where(), r.expr, r.owner), file=out)
	return errors, warnings, regs


def main(argv=None):
	parser = argparse.ArgumentParser(description='Histogram name collisions in genScan, read from the source')
	parser.add_argument('--dir', required=True, help='the top of the source tree')
	parser.add_argument('--scan', nargs='+', default=['processors', 'core'], help='directories (or files) under --dir to read')
	parser.add_argument('--exclude', nargs='*', default=['build', 'install', 'test'], help='directory names to leave out')
	parser.add_argument('--factory', default='processors/src/ProcessorList.cpp', help='the file that makes the top level processors')
	parser.add_argument('--stamp', help='a file touched when there are no errors, for the build')
	parser.add_argument('--verbose', action='store_true', help='list the names that are not checked')
	parser.add_argument('--list', action='store_true', help='print every name and who registers it')
	args = parser.parse_args(argv)
	if args.stamp and os.path.exists(args.stamp):
		os.remove(args.stamp)  # a failed check is run again by the next build
	errors, warnings, regs = Check(args.dir, args.scan, set(args.exclude), args.factory, args.verbose, args.list)
	if errors:
		return 1
	if args.stamp:
		with open(args.stamp, 'w') as f:
			f.write('{} registrations, {} warnings\n'.format(len(regs), len(warnings)))
	return 0


if __name__ == '__main__':
	sys.exit(main())
