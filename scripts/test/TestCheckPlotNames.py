#!/usr/bin/env python3
"""Tests of CheckPlotNames.py on small made-up processor sources : python3 TestCheckPlotNames.py"""

import io
import os
import sys
import tempfile

sys.dont_write_bytecode = True  # no __pycache__ left in scripts/
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import CheckPlotNames  # noqa: E402

FAILURES = []


def Check(ok, what):
	print(('ok : ' if ok else 'FAIL : ') + what)
	if not ok:
		FAILURES.append(what)


def Run(files, factory=('AProcessor', 'BProcessor')):
	"""errors, warnings, report of the checker on files {path : source} plus a factory"""
	with tempfile.TemporaryDirectory() as top:
		sources = dict(files)
		sources.setdefault('processors/src/ProcessorList.cpp', ''.join('\tp.push_back(std::make_shared<{}>(log));\n'.format(c) for c in factory))
		for path, text in sources.items():
			full = os.path.join(top, path)
			os.makedirs(os.path.dirname(full), exist_ok=True)
			with open(full, 'w') as f:
				f.write(text)
		out, err = io.StringIO(), io.StringIO()
		errors, warnings, regs = CheckPlotNames.Check(top, ['processors'], {'build'}, 'processors/src/ProcessorList.cpp', verbose=True, out=out, err=err)
		return errors, warnings, out.getvalue() + err.getvalue()


def Processor(cls, body):
	return {'processors/src/{}.cpp'.format(cls): 'void {}::DeclarePlots(PLOTS::PlotRegistry* hismanager) {{\n{}\n}}\n'.format(cls, body)}


def Merge(*parts):
	out = {}
	for p in parts:
		out.update(p)
	return out


def main():
	# a literal twice in one processor
	e, w, t = Run(Processor('AProcessor', '\thismanager->RegisterPlot<TH1D>("A_1", "t", 10, 0, 10);\n\thismanager->RegisterPlot<TH2D>("A_1", "t", 10, 0, 10, 10, 0, 10);'))
	Check(len(e) == 1 and 'AProcessor : A_1 registered twice' in e[0], 'the same literal twice in one processor is an error')

	# the same name in two processors : a warning
	e, w, t = Run(Merge(Processor('AProcessor', '\thismanager->RegisterPlot<TH1D>("X_1", "t", 10, 0, 10);'), Processor('BProcessor', '\thismanager->RegisterPlot<TH1D>("X_1", "t", 10, 0, 10);')))
	Check(not e and len(w) == 1 and 'collide only if both are in one config' in w[0], 'the same name in two processors only warns')

	# a name every scan has
	glob = {'processors/include/HistogramManager.hpp': 'namespace PLOTS {\nclass PlotRegistry {\n\tvoid Initialize(int n) {\n\t\tRegisterPlot<TH2D>("Raw", "Raw", n, 0, n, n, 0, n);\n\t}\n\ttemplate<typename T>\n\tvoid RegisterPlot(std::string name, std::string title, const HisHelper1D& h) {\n\t\tthis->RegisterPlot<T>(name, title, h.nbinsx, h.xlow, h.xhigh);\n\t}\n};\n}\n'}
	e, w, t = Run(Merge(glob, Processor('AProcessor', '\thismanager->RegisterPlot<TH1D>("Raw", "t", 10, 0, 10);')))
	Check(len(e) == 1 and 'every scan has already (PlotRegistry)' in e[0], 'a name of PlotRegistry::Initialize is an error')
	Check('0 names from a config not checked' in t, 'the RegisterPlot overloads passing their name on are not registrations')

	# a call over several lines, and the TH2Poly form
	e, w, t = Run(Processor('AProcessor', '\thismanager->RegisterPlot<TH1D>(\n\t\t"M_1",\n\t\t"t", 10, 0, 10);\n\tauto* p = hismanager->RegisterPlot("M_1", "poly");'))
	Check(len(e) == 1 and 'M_1' in e[0], 'a call over several lines and the TH2Poly form are read')

	# a for loop with literal bounds : exact names
	loop = '\tfor (int ii = 0; ii < 4; ++ii) {\n\t\thismanager->RegisterPlot<TH1D>("L_" + std::to_string(ii), "t", 10, 0, 10);\n\t}\n'
	e, w, t = Run(Processor('AProcessor', loop + '\thismanager->RegisterPlot<TH1D>("L_3", "t", 10, 0, 10);'))
	Check(len(e) == 1 and 'L_3 registered twice' in e[0], 'a loop with literal bounds gives exact names, L_3 collides')
	e, w, t = Run(Processor('AProcessor', loop + '\thismanager->RegisterPlot<TH1D>("L_4", "t", 10, 0, 10);'))
	Check(not e and not w, 'L_4 is past the loop and does not collide')

	# fmt::format with a loop counter
	e, w, t = Run(Processor('AProcessor', '\tfor (size_t k = 1; k <= 3; ++k) {\n\t\thismanager->RegisterPlot<TH1D>(fmt::format("F_{}_x", k), "t", 10, 0, 10);\n\t}\n\thismanager->RegisterPlot<TH1D>("F_3_x", "t", 10, 0, 10);'))
	Check(len(e) == 1 and 'F_3_x' in e[0], 'fmt::format with a loop counter, <= bound')

	# a string variable built with = and +=
	e, w, t = Run(Processor('AProcessor', '\tstd::string name = "V_";\n\tname += "1";\n\thismanager->RegisterPlot<TH1D>(name, "t", 10, 0, 10);\n\thismanager->RegisterPlot<TH1D>("V_1", "t", 10, 0, 10);'))
	Check(len(e) == 1 and 'V_1' in e[0], 'a string variable built with = and += before the call')

	# two loop names equal only for large counts : a warning naming the count
	e, w, t = Run(Processor('AProcessor', '\tfor (size_t ii = 0; ii < this->NumPairs; ++ii) {\n\t\tstd::string name = "C_" + std::to_string(ii);\n\t\thismanager->RegisterPlot<TH1D>(name, "t", 10, 0, 10);\n\t\tname = "C_" + std::to_string(ii) + "8";\n\t\thismanager->RegisterPlot<TH1D>(name, "t", 10, 0, 10);\n\t}'))
	Check(not e and len(w) == 1 and 'this->NumPairs > 18' in w[0] and 'C_18' in w[0], 'names equal only for large counts warn, naming the count (NumPairs > 18)')

	# an offset on the counter, no leading zeros
	off = '\tfor (size_t ii = 0; ii < this->Tags.size(); ++ii) {\n\t\thismanager->RegisterPlot<TH1D>("D_" + std::to_string(2000 + static_cast<int>(ii)), "t", 10, 0, 10);\n\t}\n'
	e, w, t = Run(Processor('AProcessor', off + '\thismanager->RegisterPlot<TH1D>("D_1000", "t", 10, 0, 10);\n\thismanager->RegisterPlot<TH1D>("D_02000", "t", 10, 0, 10);'))
	Check(not e and not w, 'an offset counter starts at 2000 : D_1000 is not reached, and no number has a leading zero')
	e, w, t = Run(Processor('AProcessor', off + '\thismanager->RegisterPlot<TH1D>("D_2005", "t", 10, 0, 10);'))
	Check(not e and len(w) == 1 and 'this->Tags.size() > 5' in w[0], 'D_2005 is reached when there are more than 5 tags : a warning')

	# a sub-processor held by an experiment processor runs with it
	sub = Merge(
		{'processors/include/ExpProcessor.hpp': 'class ExpProcessor : public Processor {\n\tstd::unique_ptr<SubProcessor> SubProc;\n};\n'},
		Processor('ExpProcessor', '\tthis->SubProc->DeclarePlots(hismanager);\n\thismanager->RegisterPlot<TH1D>("S_1", "t", 10, 0, 10);'),
		Processor('SubProcessor', '\thismanager->RegisterPlot<TH1D>("S_1", "t", 10, 0, 10);'))
	e, w, t = Run(sub, factory=('ExpProcessor', 'SubProcessor'))
	Check(len(e) == 1 and 'and ExpProcessor runs them together' in e[0], 'a name in an experiment processor and the sub-processor it holds is an error')

	# names from a config, comments, odd characters
	e, w, t = Run(Processor('AProcessor', '\tfor (const auto& [plotname, plot] : this->Plots) {\n\t\thismanager->RegisterPlot<TH2D>(plotname, plot.title, plot.bins);\n\t}\n\t// hismanager->RegisterPlot<TH1D>("K_1", "t", 1, 0, 1);\n\t/* hismanager->RegisterPlot<TH1D>("K_1", "t", 1, 0, 1); */\n\thismanager->RegisterPlot<TH1D>("K_1", "t", 1, 0, 1);\n\thismanager->RegisterPlot<TH1D>("K/2", "t", 1, 0, 1);'))
	Check(not e and '1 names from a config not checked' in t and 'not checked : processors/src/AProcessor.cpp:3 plotname' in t, 'a name from a config is counted and listed as not checked')
	Check(len(w) == 1 and 'handle badly' in w[0], 'commented calls are skipped ; a / in a name warns')

	# a part not worked out : may be equal, a warning
	e, w, t = Run(Processor('AProcessor', '\thismanager->RegisterPlot<TH1D>("P_" + this->Tag, "t", 1, 0, 1);\n\thismanager->RegisterPlot<TH1D>("P_x", "t", 1, 0, 1);'))
	Check(not e and len(w) == 1 and 'part not worked out' in w[0], 'a part not worked out only warns')

	# the exit code and the stamp
	with tempfile.TemporaryDirectory() as top:
		for path, text in Merge(Processor('AProcessor', '\thismanager->RegisterPlot<TH1D>("Z_1", "t", 1, 0, 1);'), {'processors/src/ProcessorList.cpp': ''}).items():
			os.makedirs(os.path.dirname(os.path.join(top, path)), exist_ok=True)
			with open(os.path.join(top, path), 'w') as f:
				f.write(text)
		stamp = os.path.join(top, 'stamp')
		clean = CheckPlotNames.main(['--dir', top, '--scan', 'processors', '--stamp', stamp])
		Check(clean == 0 and os.path.exists(stamp), 'no errors : exit 0 and the stamp is written')
		os.remove(stamp)
		with open(os.path.join(top, 'processors/src/AProcessor.cpp'), 'a') as f:
			f.write('void AProcessor::More(PLOTS::PlotRegistry* hismanager) {\n\thismanager->RegisterPlot<TH1D>("Z_1", "t", 1, 0, 1);\n}\n')
		bad = CheckPlotNames.main(['--dir', top, '--scan', 'processors', '--stamp', stamp])
		Check(bad == 1 and not os.path.exists(stamp), 'an error : exit 1 and no stamp, so the build stops and checks again next time')

	print('all CheckPlotNames tests passed' if not FAILURES else '{} CheckPlotNames tests failed'.format(len(FAILURES)))
	return 1 if FAILURES else 0


if __name__ == '__main__':
	sys.exit(main())
