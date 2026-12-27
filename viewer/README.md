# GenViewer

GenViewer is damm for genScan. It shows the plots of a running GenScanor or of genScan ROOT files.
You type damm's commands in a terminal console, and the plots open in ROOT canvases.
It replaces `scripts/spy.cxx` for watching scans. spy.cxx still works.

## Running

```
GenViewer                                 the console, then IN file.root or IN host:port
GenViewer -i run.root                     open run.root, only that file
GenViewer -i "run.root ROLL"              with its tree rollover files run_1.root, run_2.root ... (IN run.root ROLL)
GenViewer -i localhost:9090               watch the GenScanor listening on --port 9090 (the default)
GenViewer -i run.root -b cmds.cmd         no windows or console: run cmds.cmd, PRINT writes the plots
GenViewer -i run.root -b -e "DD Cal" -e "PRINT cal.png"
```

Like damm with X11, interactive use needs a display (X forwarding over ssh on Linux).

Any ROOT file can be opened, not only genScan output:
- 1D and 2D histograms are found in the file and its directories.
- Histograms drawn in canvases (and their pads), held in TLists, TObjArrays, folders and THStacks are listed as `canvas/pad/name` or `list/name`.
- A TH3 is listed by its projections `name:x`, `name:y`, `name:z`, `name:y_vs_x`, `name:z_vs_x`, `name:z_vs_y` (the first axis across).
- A THn or THnSparse is listed the same way, by its axis names when it has them (`labels:llr_vs_psd`), else `ax0`, `ax1` ...
- A projection holds the counts of every bin of the other axes, under- and overflow too, as ROOT's projections do.
- A file with no histograms says what it holds instead (trees and ntuples are not plots).

In the console:
- Tab completes the command name, a file path after `IN QF RF SF OU BAN CMD PRINT`, or a plot name of the file code given in the line (N without one).
- Up and Down (or Ctrl-P and Ctrl-N) step through the history. With text typed they go only through the commands that start with it, case blind: `GF` then Up gives the last `GFIT`, Up again the one before; Down past the newest gives back what you typed. Escape or Ctrl-U clears the line.
- The readline keys of a shell: Ctrl-A / Ctrl-E start / end of the line, Ctrl-B / Ctrl-F one character back / on, Ctrl-D deletes the character under the cursor (it never quits), Ctrl-K deletes to the end of the line, Ctrl-Y puts back what Ctrl-K, Ctrl-U, Ctrl-W or Alt-D deleted, Alt-. puts in the last word of the command before (press it again for older ones), Ctrl-L clears the output.
- Ctrl-C drops the line being typed (and a Ctrl-R search) and GenViewer keeps running; `END` quits. Ctrl-Z suspends it as in a shell, `fg` brings it back. On macOS, Alt-. needs Option as Meta (Terminal: Settings > Profiles > Keyboard > Use Option as Meta key; iTerm2: Profiles > Keys > Left Option key: Esc+).
- Ctrl-R searches the history backwards as in bash, case blind: type part of a command, Ctrl-R again for older ones, Enter runs the one shown, Escape or Ctrl-G puts the line back, any other key (arrows, Tab) leaves it on the line to edit.
- Option+Left / Option+Right on macOS (Alt or Ctrl + arrows on Linux) skip a word on the command line, Option/Alt+Backspace or Ctrl-W delete the word before the cursor, Alt-D the word after it. A word ends at blanks, `,`, `(`, `)`, `;` and `=`, so `MTAS_3300,MTAS_3310` is two words and a path is one. The codes of macOS Terminal (`ESC b` / `ESC f`), iTerm2 and Linux terminals (`ESC[1;3D` / `C`, `ESC[1;5D` / `C`) all work.
- The mouse wheel or trackpad, and PgUp and PgDn, scroll the output.
- The commands typed are kept in `~/.genviewer_history` across sessions. `GENVIEWER_HISTSIZE` sets how many, as a shell's `HISTSIZE` does: unset 1000, 0 no history (an old file is left alone), negative no limit. The genScan modulefile sets it to the cmake option `GENVIEWER_HISTSIZE` (default 1000, `cmake -DGENVIEWER_HISTSIZE=5000`).
- GenViewer takes the mouse for the wheel, so the terminal's own text selection needs a modifier:
  - iTerm2: hold Option while double clicking or dragging, then Cmd-C.
  - macOS Terminal: View > Allow Mouse Reporting (Cmd-R) turns the mouse back to the terminal for selecting; turn it on again for the wheel.
  - Linux (GNOME Terminal and other VTE terminals, Konsole, xterm, kitty, Alacritty, WezTerm): hold Shift while double clicking or dragging, then Ctrl-Shift-C, or paste the selection with the middle button.
  - Over ssh the selection is done by the terminal on your own computer.

### Saving the screen (SAVE, VIEW)
`SAVE screen.cmd` writes the screen as GenViewer commands, and `CMD screen.cmd` builds it again (the next day, or for a figure made again). Without a name it writes `genviewer_HHMMSS.cmd`; it does not write over a file unless `REPL` is added. The file is plain commands to read and edit: the sources (`IN`, `QF` ... with `ROLL`, a live scan by host:port), `OU`, `BAN`, `XYF`, the symbols, every display setting, the fit setup, `LIVE` and the `RATE` monitors of a running scan, `FIG` and every window with its plots (overlays and norm factors), the part shown, `KRUD`, the axis titles, legend entries and position, labels, pointer lines and XY lines. The plots made in the session (the buffers M, the projections P, the snapshot T) can not be read again, and the expand and sum markers are set with the cursor keys: `SAVE` leaves those out and says so (O1 / O2 write the buffers to the OU file, from where they can be shown). Damm's `SAV` (fit values to the peak library) is a different command.

`VIEW 300,1300` shows that part of the plot in the active window (`VIEW 0,4000,30,40` on a 2D one), and `VIEW` alone prints the part shown, also after a zoom with the mouse in the canvas. `DL` / `XC` / `YC` set the ranges of the next displays; VIEW is for the window as it is.

## Live scans
- `IN host:port` connects to the scan. The scan tells GenViewer its output file and its pid.
- `LIVE 2` reads the plots on screen again every 2 s, and `U` reads them once.
- When the scan ends, GenViewer waits for GenScanor to write `<prefix>.root`, then shows the same plots from the file and keeps the windows as they were.
- GenViewer never changes or zeroes the plots of a scan.


### What came in since (SNAP, file code T)
`SNAP` copies the plots of N shown in the windows (`SNAP Q` those of Q, `SNAP N Raw_* Energy` the plots named, by ID, name or glob). File code `T` is then each plot as it is now minus its copy: `D T Energy` or `DD T Raw` shows only the counts that came in since the snapshot, and with `LIVE 5` it follows the scan. T is a file code like the others, so sums, the cursor, fits, gates and projections (`GX T Raw,...`), `HADD T Raw,Recent` and `PRINT` all work on it; the title says `(since 14:02:31)`. Nothing in the scan is zeroed. `DSNAP` shows the time, age, plots and memory of the snapshot (a copy keeps the plot's own type, `Raw` at 65536 x 208 TH2I is 54 MB; `SNAP` warns above 1 GB), `SNAP OFF` or `CLO T` drops it. A new `IN` on the code it came from drops it too; when the scan ends and GenViewer opens its output file, T goes on from the file (the end of the run minus the snapshot). A plot whose bins changed since the snapshot can not be shown from T.

### Rate monitors (RATE, DRATE)
`RATE Energy,600,720` starts monitor 1: the counts per second coming into 600..720 of Energy, `RATE N Raw,0,4000,30,40` a rectangle of a 2D plot, `RATE Raw_*,0,65535` one monitor per plot that matches (a dead detector among many), `RATE Energy` the whole plot. Add `MIN 50` for a warning when the rate stays below 50 counts/s for two samples in a row (a highlighted line, also in genviewer.log, and another when it is back). The monitors sample in the background every 10 s (`RATE EVERY 2`), with or without `LIVE` and whether the plot is on the screen or not; the rate is the change in counts over the time between two samples on the computer GenViewer runs on, so it is the rate at which data reaches the scan. The status line shows the last rates (`RATE 1:412/s 2:0/s!`, `!` below MIN, `-` stopped). `RATE` alone prints the table (now, mean, min, max, since, samples, MIN, state and the bytes a sample reads: each sample reads the whole plot over the socket, as LIVE does, so big 2D plots cost more), `RATE OFF` stops them all and `RATE OFF 2` one. Counts that go down (the scan started again) start the monitor again, and when the scan ends the monitors stop with their mean rate. RATE needs a running scan.

`DRATE` draws the rate of every monitor (`DRATE 1 3` of those) against the time of day in the active window, the last 1000 samples, updated with each sample; `LOG`, `LEG` / `LEGL`, `XLAB` / `YLAB` / `TLAB` and `PRINT` work on it.

## Commands
`H` lists the help items, and `H FILE`, `H DISP`, `H 2D`, `H CURS`, `H BAN`, `H BUF`, `H PROJ`, `H FIT`, `H SYM`, `H LABL`, `H LIVE` (SNAP, RATE) show the commands. `H COMMAND` (`H FIG`, `H ZC`, `H PBY`) shows the help of that one command with its section, and below it the other lines that name it.
They follow damm: the same names, the same lists (`D 3 TO 9`, `D 0.5 12` normalises by 0.5), symbols, `LOOP N ... ENDL` and command files (`CMD file`).

genScan names its plots, and damm numbered them:
- `DIR` gives every plot a 4 digit ID (`DIR MTAS_33*` or `DSUM Q Raw_[0-3]` lists only the plots that match), and a command takes the ID, the name or a glob (`D 9287`, `D MTAS_3300`, `D Raw_*`). The status line shows the ID and name of the plot in the active window.
- The ID is a hash of the name (FNV-1a mod 10000), so a plot has the same ID in every file and scan, live or from the file, whatever other plots there are. Two names can share a hash (about one pair in 140 plots, 20 in 1000): the name that sorts first keeps it and the other takes the next free number, marked `*` in `DIR`. Such an ID only moves when a new plot shares its hash and sorts before it. `IDA TO IDB` takes the plots whose IDs are in the range. A glob has `*` (anything), `?` (one character) and `[...]` (one of the characters: `MTAS_33[01234]0` or `MTAS_33[0-4]0` is MTAS_3300 MTAS_3310 MTAS_3320 MTAS_3330 MTAS_3340, `[!5]` or `[^5]` anything but 5). Names and globs ignore case (`D mtas_3300` is MTAS_3300); the exact name wins, and a name that fits several plots but for case asks for the case. Blanks, `,`, `(` and `)` split the line as in damm, so regex groups like `(a|b)` can't be used.
- File codes as in damm: N (IN), Q R S (more sources), O (OU output), P (projections), and M (the buffers B1 and B2, `D M 1`).
- `ZC LO,HI` is ROOT's SetMinimum / SetMaximum for the active window, redrawn at once: the colour axis of a 2D plot exactly as drawn (so with summed bins it is the summed counts the axis shows; `ZMM` instead takes counts in one original bin and scales them with the summing, and each of the two clears the other) or the y range of a 1D one (as `DMM`). `X` keeps one side automatic (`ZC X,500`), `ZC` alone makes both automatic. It holds for every window of that kind.
- `ZINT VIRIDIS` (or any ROOT palette by name or number, 51 to 113, e.g. `ZINT 112`) sets the 2D colours and redraws the 2D windows; `ZINT COLR` is Bird (the default), `ZINT GREY` or `GRAY` the grey scale (dark to light from the background colour), `ZINT INV` reverses the palette set, and `ZINT` alone lists the names.
- `ZCON` draws the 2D plots as contour lines, ROOT's CONT1Z (the levels told apart by line style, the colour scale beside them, `cont1` with ZSOF), with ZLEV levels on the ZLIN / ZLOG scale ; `ZCOL` goes back to colour boxes (the default). Both redraw the 2D windows ; SAVE keeps the choice.
- `KRUD 5` shows the active 1D window with 5 bins summed into one (ROOT's RebinX, every plot of the window; the title ends in `(KRUD 5)`), `KRUD` alone gives the plots' own bins back. It stays for the next plots of that window. Only the display changes: fits, sums and gates use the plot's own bins, while the fit curves, centroid lines and the cursor's count follow the wider bins.
- `KRUD2 4` shows the active 2D window with 4 x 4 bins summed into one, `KRUD2 4,10` 4 in x and 10 in y, `XKRUD 4` and `YKRUD 10` one axis only; `KRUD2`, `XKRUD` or `YKRUD` alone give the plot's own bins back (both, x, y). The groups count from the first bin of the plot, so they stay put when you zoom; on a plot too big to show bin by bin the display sums whole groups on top (the title says both). The cursor's count is the group's; sums, gates, projections and bananas use the plot's own bins. A window going from 1D to 2D or back starts without KRUD.
- `PRINT file.png` saves the whole canvas; `PRINT WIN file.png` only the active window and `PRINT WIN 3 file.pdf` window 3, drawn again alone at the size of the whole canvas (labels, legend, ranges and palette as on the screen).
- `LEG` puts a legend in every 1D window: a line in each plot's colour with its name, the file code added when two files give the same name (`Q Energy`) and the factor of a scaled plot (`D 2.0 Energy` gives `Energy (x2)`). `LEG TL`, `TR` (the default), `BL` or `BR` picks the corner, `LEG OFF` takes it away; stacked windows (`ST`) get one per pane. It lasts through redraws and `PRINT`.
- `LEGL 2 background (x2)` gives entry 2 of the active window's legend that text instead of the plot name (as typed, `#latex` works), `LEGL 2` the plot name again, `LEGL` every entry; the texts go with the window until it shows another plot. `LEGM -0.2,0.1` moves the active window's legend a fifth of the window left and a tenth up from its corner, `LEGM LEFT` (`RIGHT`, `UP`, `DOWN`, optionally with a step, 0.05 without) moves it a step on, `LEGM` alone puts it back; it stays inside the window and is kept for the next plots in it.
- `XLAB E_{#gamma} (keV)`, `YLAB Counts / keV`, `ZLAB` (2D colour axis) and `TLAB` (the title above) label the active window instead of the histogram's own titles; ROOT's `#latex` works, the text keeps its case and commas (`;` still starts a comment), and `XLAB`, `YLAB` or `ZLAB` alone goes back to the histogram's title, while `TLAB` alone hides the title above the plot. The labels last through redraws and `PRINT`, until the window shows another plot. `CTIT X Y` (or `XY`, `Z` ...) puts those axis titles at the middle of their axis in every window, `CTIT OFF` back at the end. `TOFS Y 1.6 Z 1.3` moves those titles further from their axis (ROOT's title offset, 1 the usual distance) and widens the margin on that side so the title still fits; `TOFS OFF` gives the histograms' own offsets back.
- `PBY Raw,7` is the x spectrum of y bin 7 alone (one channel of Raw), `PBY Raw,7,12` two of them, `PBY Raw 7 TO 12 [INC]` one per bin. They go to P as `Raw_y7` ... (and to the OU file when one is open) and are drawn at once, `ST` first draws them one under the other. `GY Raw,7,7` gives the same spectrum in B1. `PBX` does the same with the x bins, the y spectrum of each, to P as `Raw_x7` ... (as `GX Raw,7,7`).

- Labels as in damm: `LA7 text` (`LA8`, `LA9`) adds a line to one of three label blocks (10 lines each, `#latex` works: `LA7 ^{137}Cs 662 keV`), `LAZ7` clears a block, `LAL` lists them and `LAC GREE` sets the colour of what is placed next (damm's WHIT RED GREE BLUE RG RB GB, or COL's 1-7). In cursor mode the keys `7` `8` `9` put that block with its upper left corner at the cursor and take it off when pressed again; `0` locks the labels of the window, so they keep their text and the blocks can be filled again for more labels. A label not locked follows its block as it changes. `=` adds a point to a pointer line from a label to a feature, `-` takes the last point off and `;` ends the line. For command files and batch runs `LAP 7 X,Y` places a block at X,Y (in the plot's units), `LAP 7` takes it off, `LAP 0` locks, `LAV X1,Y1,X2,Y2 ...` draws a pointer line, and `LAJ` takes every label and pointer line off the active window.
- XY lines as in damm: `XYF file` reads sets from an ASCII file of `XYDATA ID [XLEN YLEN]` lines each followed by its `X Y` lines (`;` or `#` start a comment), `XYI` lists them, `XYD 1 3` draws sets 1 and 3 as lines over the active window with their ID beside them, `XYP` the same with the points marked, and `XYC KOL` sets the colour. As in damm, drawing an ID a second time takes it off, and `XYD` alone uses the IDs before. X and Y are in the plot's units (Y is counts on a 1D plot); with XLEN the x values run from 0 to XLEN over the whole x axis (damm's histogram length), YLEN does the same for y on a 2D plot. They are for display only, not data.
- `AXOF` draws the active window (or `AXOF 2 3` windows 2 and 3) without axes, `AXON` with them; it stays for the next plots of the window. Labels, pointer lines and XY lines last through redraws, zooms, `LIVE` and `PRINT`, and go when the window shows another plot.

- `HADD` and `HDIV` work on whole 1D or 2D plots as damm's, with the `OU` file as damm's output HIS file. `HADD kf IDI,IDO,FI,FO` makes IDO of the OU file FO × IDO + FI × IDI (FI and FO are 1 when left out); when the OU file has no IDO yet it starts as FI × IDI, so `HADD Signal,Clean` then `HADD Background,Clean,-0.3` writes a background-subtracted 2D plot. `HDIV kf IDI,IDO,FI` makes IDO FI × IDI / IDO bin by bin, 0 where IDO is 0 (ROOT's Divide, errors propagated). IDI comes from file kf (N without one, any of N O P Q R S M), both need the same bins, the overflows are included, and `DD O Clean` shows the result.
- `HCOP kf IDI,IDO,F` copies F × IDI into the OU file as IDO (a new plot, or one with the same bins). Gain shifts of whole 1D and 2D plots go as in damm: `GSX XI1,XI2 XF1,XF2` sets the x shift (XI1 goes to XF1 and XI2 to XF2, in the plot's axis values; for the usual channel axes these are channel numbers), `GSY` the y shift, `GSXOF` / `GSYOF` turn one off and `HSTA` shows the files open and the shifts. `SHIF kf IDI,IDO,FI` writes FI × IDI shifted as IDO, `SHAD kf IDI,IDO,FI,FO` makes IDO FO × IDO + FI × the shifted IDI. The counts of each bin are spread evenly over the bins of IDO they cover after the shift, so IDO can have other bins than IDI (a new IDO takes the bins of IDI); counts shifted past the ends are lost and the overflow bins of IDI left out, and the command says how many. All of these write TH1D / TH2D, so factors and shifts keep their fractions.

Sums (`SUM`, `SUM1`, `DSUM`, the `S` and `A` cursor keys) count only the real bins, as damm does.
Each sum also shows the underflow and overflow counts separately (per axis for 2D, outside the polygons for TH2Poly).

## Colours
The canvas starts in dark mode, black background and white axes. `LIGHT` switches to ROOT's white background and black axes (for a PRINT on paper, say), `DARK` switches back. PRINT writes what is on the screen.

## Cursor mode
`C` gives the keys to the canvas window. The mouse is the cursor, the keys are damm's one-key commands, and `Q` gives the keys back to the console.
- Damm's arrow-key functions are on `,` `.` (or left/right: expand lo/hi). Up/down (PgUp/PgDn) pan.
- `H CURS` lists the keys for 1D, 2D (bananas) and fit displays (`DS`).
- The status line shows the cursor x, y and the counts under it.

## Bananas
Bananas are saved as `<prefix>_B<ID>.Cut.cxx` (`BAN prefix`; storing one with no BAN file open asks for the prefix, a batch run gives an error instead). That is the TCutG macro format `CUTS::CutRegistry` and GenTCutManipulator read, so a gate drawn in GenViewer can go straight into a config.

## Fitting
The fit is damm's FIT and GFIT, with the same peak shape:
- Gaussian with lo and hi side tails, on a power series background.
- Linear intensities, and Minuit2 for positions, widths and tails, with damm's VX VW VALO VAHI kinds.
- RELI groups and the WOOD step under the peaks are supported.

### Calibration from fitted peaks (CALF)
Every `FIT` and `GFIT` puts its peaks in the CALF list (position, its error, FWHM and plot, lowest position first; a peak fitted again replaces its entry, a peak whose position was fixed is left out since it has no error). `CALF` alone lists them. Give the energies in the order of the list, `-` for a peak to leave out:
```
CALF 661.657,-,1173.228,1332.492          ; a line, E = A + B x
CALF 661.657,-,1173.228,1332.492 DEG 2    ; quadratic, from 3 peaks
CALF 2=1460.82                            ; or the energy of one entry, the others kept
```
The fit is weighted by the centroid errors (through the slope, so in keV). It prints A, B (and C) with their errors, chi2/ndf, and for every peak the energy given, the energy of the fit, how far off it is in keV and in sigma (more than 3 sigma is flagged) and its FWHM in keV. A warning says when the peaks come from different plots. **CALF does not change `CAL` or `ECAL`**: it prints the two commands to copy, and `CALF USE` sets both to the last fit. `CALF DEL 3` drops an entry, `CALF CLR` empties the list. The results also go to genviewer.log.

`CALF SCALE` fixes the offset at 0 (E = B x, the scaling calibration often used for MTAS); one peak is then enough, two are checked. `CALF FREE` fits the offset again.

### Matching lines to peaks (CALF MATCH)
`CALF MATCH` works out which peak of the CALF list is which line, gives them their energies (and clears the others), then runs CALF:
```
CALF MATCH CO60 CS137                     ; sources from gamma_sources.txt
CALF MATCH 661.657,1173.228,1332.492 GAIN 0.4,0.6
CALF MATCH K40 SCALE                      ; offset 0, one line on the biggest peak in GAIN
```
Every pair of peaks against every pair of lines sets a gain and an offset (one peak and one line with SCALE). The lines are put on the nearest peak within the window (TOL, by default the larger of the peak FWHM and 1% of the energy). The assignment with the most lines on peaks wins, then the smallest residual, then the strongest lines. It lists what matched, the lines without a peak and the peaks without a line, and warns when another assignment is almost as good: then GAIN LO,HI and OFFSET LO,HI narrow it. Sum peaks (CO60 2505.7 ...) are used only with SUM.

The sources are in `viewer/data/gamma_sources.txt`, installed to `share/genviewer/gamma_sources.txt`. `~/.genviewer_sources` (or the file named by `GENVIEWER_SOURCES`) is read after it, and a source there replaces the one of the same name. Lines are `SOURCE ENERGY UNCERTAINTY INTENSITY [sum]`, `;` or `#` start comments. `CALF MATCH SRC` lists them. **The values in the installed file have not yet been checked against NNDC.**

### Calibrating every channel of a 2D plot (CALX)
```
CALX Raw CO60 K40 FWHM 60 MIN 5000 GAIN 0.8,1.5
CALX                         ; the table
CALX DRAW B                  ; the gains against the channel
CALX SHOW 44                 ; channel 44 in P, its peaks in the CALF list
CALX SET 44                  ; after fitting it by hand and CALF : the row takes that calibration
CALX XML config.xml new.xml  ; a copy of the config with the new calibrations
```
For each y row (a channel, as in `Raw`) with at least MIN counts (1000) CALX finds the peaks (the FIND settings or FWHM, in x units, within X LO,HI), matches the lines as CALF MATCH does, fits each matched peak with one gaussian and fits E = A + B x (DEG 2: + C x^2, SCALE: A = 0). The status is `ok`, `low counts`, `no match`, `too few fits`, `unchecked` (as many peaks as parameters, so nothing checks it), `poor fit` (a peak more than 5 sigma off) or `outlier` (a gain more than 3 spreads, 1.4826 MAD, from the median of the ok rows). `CALX OK N` takes a flagged row, `CALX OK ALL` all of them, `CALX DROP N` leaves one out, `CALX WRITE file.txt` writes the table.

`CALX XML in.xml out.xml` writes a copy of a genScan config in which the `<Calibration>` of every good row is replaced; `in.xml` is never changed and the changes are listed. The row is the global channel `slots*channels*crate + channels*module + channel`, with GenScanor's `--max_slots` (13) and `--max_channels` (16), given by SLOTS and CHANNELS when the scan used others. For a plot that is already calibrated (`Cal`) add REL: the new polynomial is put on top of the old one from the config. CALX does not know whether the result is right: look at `CALX DRAW` and `CALX SHOW` of the flagged rows before using the file.

`CALX DRAW FWHM 662` draws the resolution of every row at 662 keV, from a fit of FWHM^2 = a + b E (+ c E^2 from four peaks) to the row's peaks.

### Resolution (CALW)
`CALW` fits the widths of the peaks in the CALF list that have energies (the energy calibration from the last CALF turns each FWHM into keV). It fits damm's standard width in x units, W = A + B sqrt(x) + C x, and the usual FWHM(E) = sqrt(a + b E + c E^2) in keV, each weighted by the width errors of the fits, and lists every peak with how far off it is. `CALW DEG 2` drops the last term. `CALW AT 662` gives the FWHM there with its error, `CALW DRAW` the points and the curve. `CALW USE` sets `FW` to the fit, so new peaks (PK, GFIT) start with the measured width; nothing changes until then.

### Efficiency (EFF)
```
GFIT ...                                  ; the peaks of a source run
CALF MATCH EU152
EFF ADD EU152 ACT 37 KBQ 3% DATE 2015-03-01 MEAS 2026-12-20 LIVE 3600
CALF CLR ... the next source the same way
EFF                                       ; the fit and the table
EFF AT 1332.5
EFF DRAW
```
`EFF ADD` takes the peaks of the CALF list that are lines of the source with an intensity (sum peaks are left out and listed). The efficiency of each peak is its area / (intensity x activity x live time). The activity is corrected from `DATE` to `MEAS` with the HALFLIFE of the sources file and for the decay during the run (REAL, or LIVE). **LIVE is the live time**: GenViewer does not know the dead time, and genScan does not write a live time to its output. The fit is ln eff = sum a_i ln(E / 1000 keV)^i (`EFF DEG 1` to 5, 3 by default), weighted by the area and intensity errors; the activity uncertainty is common to all the peaks of a source, so it is kept out of the fit and given apart by `EFF AT`. `EFF REL` fits the relative efficiency: each source after the first gets its own scale and only the shape is shared, so sources without an activity can be used (Eu152 with Ba133). `EFF DEL N`, `EFF CLR` and `EFF WRITE file.txt` (the coefficients, their covariance and the peaks).

EFF does not correct the summing of cascades (Co60, Eu152, Ba133 ...), which lowers the single lines in close geometry, and a near 4 pi detector like MTAS has no single-line efficiency to speak of: EFF is for HPGe, LaBr, clovers and such. The half-lives and intensity errors in the sources file are, like the rest of it, **not yet checked against NNDC**.

### Gain drift through a run (DRIFT)
```
DRIFT MTAS_4200 PEAK 1460 FWHM 100        ; energy on x, run time on y
DRIFT                                     ; the table
DRIFT DRAW                                ; the factors against the time
DRIFT FIX                                 ; what the drift costs : the peak summed corrected and as it is
```
DRIFT fits the peak in the whole plot first (from PEAK and FWHM, or WIN LO,HI) and takes ±2.5 of its FWHM as the window. The time axis (y, or x with `X`) is cut into slices of at least MIN counts in the window (500; `SLICE N` for N bins each), so a quiet stretch makes a longer slice. Each slice is fitted (one gaussian on a line) and its factor is REF / x: REF is the energy given (`REF 1460.8`), the first slice (`REF FIRST`) or the whole plot (`REF ALL`, the default). With `PEAK2 X2` (and `REF E E2`) each slice gets a gain and an offset. `TRACK` moves the window with the peak, for drifts wider than the window. A slice off both its neighbours the same way by more than 3 errors is a `jump`; a step that the slices after it keep is not. `DRIFT SHOW N` puts a slice in P, `DRIFT DROP N` / `DRIFT OK N` leave one out of FIX or take a flagged one.

`DRIFT FIX` gain shifts each good slice (damm's gain shift, the counts spread evenly within the bins) and sums them into `P ID_fixed`, next to the same slices as they are in `P ID_sum`, and prints the FWHM of the peak in both. `DRIFT WRITE file.txt` writes the slices and factors. genScan has no time-dependent correction to read that file: DRIFT measures the drift and shows what correcting it would give.

### The same fit in many plots (MFIT)
```
PZOT
PK 1460
MFIT MTAS_3220 MTAS_3230 MTAS_3240 1250,1700 FIT   ; or 3 to 40, MTAS_32*, Q MTAS_3200 ...
MFIT                                               ; the table
MFIT DRAW X                                        ; the positions against the plot
MFIT SHOW 2                                        ; that plot fitted again, drawn, in the CALF list
```
MFIT applies the fit setup as it is (the library peaks in the region, the background, the widths, tails and limits) to each plot in the region given as the last two numbers, or the `[ ]` region. It uses GFIT, FIT or LFIT, by default the method of the last fit. Each peak gets its position, energy (with ECAL), FWHM and area with their errors, and each plot its chi2/ndf and a status: `ok`, `empty` (fewer than MIN counts in the region, 100), `fit failed`, `pinned` (a position DXMAX from its start, or with FIT a width at WLIM: `DPX STEP,DXMAX` widens the position limit) or `poor fit` (chi2/ndf above 5). `TRACK` moves the library and the region of each plot by how far its top is from the top of the first plot, for plots whose gains differ a little. `MFIT DRAW X|E|FWHM|AREA|CHI [N] [REL]` draws peak N against the plot's place in the list (REL divides by the first plot), `MFIT DROP N` leaves a plot out of it, `MFIT WRITE file.txt` writes the table.

### Half-lives from a time spectrum (DECAY)

`DECAY ID LO,HI` fits a 1D time plot (a buffer or a projection works too) by Poisson maximum likelihood with Minuit2. With few counts per bin a chi2 fit pulls the half-life short; the likelihood does not. The models:

| MODEL | what | parameters |
|---|---|---|
| `1` (default) | one decay and a flat background | B N1 T |
| `2` | two independent decays | B N1 T N2 T2 |
| `PD` | a parent and its daughter (Bateman, no daughter at LO) | B N1 T T2 |
| `PDN` | a parent, its beta daughter (from 1 - PN) and beta-n daughter (from PN) | B N1 T T2 T3 PN |

The PD and PDN shapes are those of `SingleDaughterPairImplantationCurve` in `fitters/src/PeakFitFunctions.cpp`. N1 and N2 are the decays after LO, B the background per bin, T the half-lives in the plot's time unit (read from the axis title, `(s)`, `(ms)`, `(min)` ..., or `UNIT`).

```
DECAY Dt 0,300                         ; one half-life and the background
DECAY Dt 0,300 MODEL 2 T 3 T2 30       ; two, with start values
DECAY Dt 0,200 MODEL PD FIX T2 20      ; the daughter known
DECAY Dt 0,300 MODEL PDN FIX T2 15 FIX T3 40   ; the parent and PN
DECAY Dt 0,300 LIM T 1,5 BKG 200,300 MINOS     ; a limit, the background from a late region, asymmetric errors
DECAY DRAW                             ; the fit, each part and the background over the plot (LOG for a log scale)
DECAY DRAW RES                         ; (data - fit) / sigma
DECAY WRITE dt_fit.txt
```

`BKG FIX B` fixes the background per bin; `CHI2` uses chi2 with the plot's errors. A plot whose contents are not whole numbers (a rate) is fitted with chi2 and a warning. The result gives the deviance/ndf and Pearson's chi2/ndf. Warnings: a parameter at its LIM, a free half-life at the edge of what DECAY allows (a false minimum, common with three free half-lives in PDN: FIX the daughters you know), and a range shorter than 1.5 half-lives. Beam-on/beam-off cycles are not modelled.

### A SNIP background (SNIP)

`SNIP ID` takes the SNIP background of a 1D plot (a buffer too) with `SNIPBackground` from `fitters/include/PeakLocator.hpp`, the one `FIND` uses. B2 gets the background and B1 the plot less it, so `D1`, `SUM1`, `O1` and the fits work on the net spectrum. `LO,HI` gives the gross, background and net counts there; the net error is that of the counts, the background is taken as exact.

```
FW 14,0,0
SNIP Sn                      ; ITER 2 FWHM in bins (28), SMOOTH 3/4 of it (21)
SNIP Sn 1976,2024            ; and the counts of a peak
SNIP Sn ITER 40 SMOOTH 31    ; set both
SNIP Sn SMOOTH 1             ; no averaging : SNIP as FIND uses it
SNIP DRAW                    ; the plot with its background again
```

ITER, the largest clipping window, should be about 2 FWHM: smaller and the background climbs into the peaks (a warning says so). SNIP alone keeps the low side of the noise. On a test spectrum with 50 to 2000 counts per bin it came out 6 to 30 % low; averaging over about 3/4 of ITER first (the default) brought it within a few % and the peak areas within 1 %. Very wide averaging flattens narrow peaks (SMOOTH 41 with ITER 28 lost 1 % of a peak). With few counts it is still low: a flat 2 counts per bin came out 24 % low with SMOOTH 21 and 8 % with 81, and a warning is given when counts per bin times SMOOTH is under 200. The edges of the plot are less reliable, the windows shrink there.

### Fitting on a SNIP background (SB)

`SB` makes GFIT, FIT and LFIT fit their peaks on the SNIP background of the whole plot (the edges of the plot are less reliable, so the whole plot is used, not only the fit region), with the defaults of `SNIP`: ITER 2 FWHM from `FW`, SMOOTH 3/4 of ITER.

```
SB                    ; fixed : the SNIP background is subtracted, only the peaks are fitted
SB SCALE              ; its size s is free (one more linear parameter), DR gives s +- ds
SB ADD 1              ; and 1 to 3 polynomial terms on top
SB ITER 20 SMOOTH 15  ; set the SNIP windows
VB                    ; back to the polynomial (NBC), FB to the background points
```

MFIT takes SB too, each plot with its own SNIP background; DRIFT and CALX build their own fit setups and keep their polynomial.

Where it helps and where it does not, on test spectra with a 20000 count peak (FWHM 18.8) on a falling continuum:

| | region 950-1050 | 850-1180 | 700-1300 |
|---|---|---|---|
| GFIT (2 terms) | 19810 | 19697 | 19085 |
| FIT NBC 3 | 19868 | 19955 | 19945 |
| SB | 19999 | 19999 | 19999 |

On a smooth continuum the SB area does not depend on the region. With a Compton-edge-like step 100 channels above the peak, SNIP clips the shoulder of the step as if it were a peak and the background comes out 27 % low under the peak (SB gave 25000, SB SCALE 20300 to 22400 depending on the region, the polynomial 19764 to 22320). So DR checks the data against the fitted background on each side of the peaks (points more than 1.5 FWHM from every peak) and warns when either side is off by more than 3 sigma and 3 %; MFIT gives such a plot the status `bkg off`. A free size (SCALE) does not hide it: the data are then over on one side and under on the other. With SB fixed, the area errors are those of the counts alone.

### The step under the peaks (WOOD)

`WOOD ON` is damm's Woods-Saxon "jog" under each peak, 1 / (1 + exp(4.714 (x0 - x) / FWHM)), proportional to the peak's intensity with one size for all the peaks of the fit; it is the same idea as the step of RadWare's gf3. DR gives the step of each peak (the background above it less below it) in % of the peak's height with its error, and says when it is not significant. MFIT has a step % column with WOOD ON, `MFIT DRAW STEP` and the step in `MFIT WRITE`.

On the 1460 keV peak of MTAS_3200 (gainmatch_001, 1250-1700, NBC 2) WOOD took chi2/ndf from 3.6 to 1.2 with a step of -7.9 +- 0.2 % (the background higher below the peak) and moved the position by 2.2 keV. It is not in CALX and DRIFT: in CALX's window of 1.5 FWHM each side of one line the step, the slope and the position trade off (channels that were ok moved by up to 20 % in gain), and in DRIFT's slices of about 2000 counts it made the factors 37 % less precise without changing the drift, since DRIFT measures positions relative to the whole plot.

### Fits that end at a limit

GFIT and FIT vary a position within DXMAX of its start (`DPX STEP,DXMAX`), a width within WLIM times its start and the asymmetries within ALIM. A parameter the search leaves at one of these limits is decided by the limit, not the data, and its error means nothing. Each fit now marks such a peak `at DXMAX`, `at WLIM` or `at ALIM` on its row and adds a warning naming the command that widens the limit. Fixed parameters (`VX FIX`, fixed peaks) and LFIT are never marked. GFIT's limits are taken from the width it really starts from (the half height width of the tallest bin), and MFIT's `pinned` uses these marks.

### Intensities from the efficiency curve (PEAKS)

`PEAKS` takes the peaks of the CALF list (every FIT and GFIT) and the `EFF` curve and gives, for each peak, E, the area, the efficiency at E and N = area / eff, the number of gamma rays emitted in that line, each with its relative error. The energy is the one given to the entry (CALF, CALF MATCH), or else the position through ECAL or CAL.

- `PEAKS PLOT name` keeps the peaks of one plot (the EFF curve belongs to one detector).
- `PEAKS REF N|E [S]` adds I = S N / N_ref (S is 100 by default) relative to CALF entry N or to the peak nearest E keV. The error of a ratio uses the covariance of the EFF fit, so the error of the curve mostly cancels between close lines: on the test spectrum 320 against 300 keV has 0.02 %, where adding both efficiency errors would give 0.36 %.
- `PEAKS LIVE T` gives N per s; it needs `EFF ABS`. With `EFF REL` the curve has the scale of the first source and only the REF ratios mean something.
- Peaks outside the energies of the EFF points are flagged `extrapolated`, and peaks whose fit ended at DXMAX, WLIM or ALIM `at a limit`. The activity errors are named apart: they scale every N alike and leave I alone.
- `PEAKS WRITE file.txt [REPL]` writes the last table.

Not done: coincidence summing corrections, the MFIT table as the source of the peaks, and total absorption spectra like the MTAS sums, where a peak is not one gamma line.

### One decay fit per gate (DGATE)

`DGATE` runs the DECAY setup on several gates and puts the half-lives in one table, to check that every line of a decay gives the same T.

- `DGATE IDS LO,HI [DECAY options]` : one DECAY per time plot of IDS (as D takes them).
- `DGATE [kf] ID GATE LO,HI [BG LO,HI [LO,HI]] [GATE ...] TIME LO,HI [YE] [JOINT] [DECAY options]` : gates on the energy axis of an energy (x) against time (y) plot, `YE` for energy on y. A gate is the same projection as GX. The time spectrum of its BG windows, scaled by the ratio of the widths s, is fitted with the gate : in each time bin the gate's counts are Poisson with mean decay + B + s beta and the BG windows' counts Poisson with mean beta, and beta is solved for in each bin (the positive root of a quadratic, as Barlow and Beeston do for a template of few counts), so the fit stays a Poisson likelihood with no more parameters, a background that decays with its own half-life is taken out, and the noise of the BG windows is in the errors. On the test data a 10 s line on a continuum that decays with 40 s came out at 11.69 +- 0.10 s with a flat B alone and 9.92 +- 0.10 s with BG windows. On 300 toy gates the pulls of T spread by 1.01 (BG windows twice the gate's width) and 1.04 (half of it), with deviance/ndf 1.01 and 1.03; with the BG windows taken as known, as DGATE did at first, the spreads were 1.15 and 1.57 : the errors were too small.
- The table : counts, T (and T2), deviance/ndf and a status (ok, empty, fit failed, at a limit, low counts) for each gate, the weighted mean of the ok gates with its chi2/ndf, and the gates more than 3 sigma from the others (the worst against the mean of the rest, taken out one at a time).
- `JOINT` (or `DGATE JOINT` afterwards) fits the ok gates in one likelihood with the half-lives (and PN) shared and B and N per gate. DGATE warns when it differs from the weighted mean by more than their errors.
- `DGATE SHOW N` puts gate N's time spectrum in B1 and draws its fit as DECAY DRAW does (the BG part as "background gates"), `DGATE DRAW` T against the gate centre (the plot number for IDS) with the mean and the joint fit, `DGATE DROP N`, `DGATE CLR`, `DGATE WRITE file.txt [REPL]`.

Not done : gates on two energies, other models per gate, a background shape other than a flat B plus the BG windows.

### Which sources the peaks could be (IDENT)

`IDENT` takes the peaks of the CALF list (`IDENT FIND` : the FIND marks of the active window) and the lines of `gamma_sources.txt`, `background_lines.txt`, your `~/.genviewer_sources` and the files of `IDENT LIB file`, in that order. The energy of a peak is its position through ECAL or CAL (not the energy CALF MATCH gave it). A line is a candidate within 3 sigma, sigma = sqrt(dE^2 + dline^2 + TOL^2), TOL the FWHM / 6 unless `IDENT TOL keV`.

- Each peak : its candidates, the lines of the likely sources first, then escapes and sums, then the lines of the unlikely sources.
- Each source, the most likely first : the lines seen, and the lines missing : in the energy range (the plot's axis, the shown range for FIND) and with an area expected from the lines seen (area per % of intensity, times the efficiency with an EFF curve) at least that of the smallest peak of the list (half of it with EFF). Without areas (FIND) a line is missing when it is at least half as strong as the strongest line seen. A source is unlikely when its missing lines have half the intensity of those seen or more. With EFF the areas of a source's lines are compared with their intensities and the line that does not follow is named (another line in that peak ?).
- The single and double escapes (E - 511, E - 1022) of the lines seen above 1022 keV (`NOESC` : not) and the sums of two lines of a source are named too. `ONLY SRC,...` keeps some sources, `IDENT DRAW` puts a label (^{208}Tl) on each peak, `IDENT WRITE file.txt [REPL]` the tables.

`background_lines.txt` has the natural background : K-40, the U-238 chain (RA226, PB214, BI214, PB210, PA234M), U-235, the Th-232 chain (AC228, PB212, BI212, TL208), the annihilation line and the Pb K X-rays, the gamma rays of at least 0.5 % per decay of each nuclide, from NNDC NuDat 3 (fetched 2026-12-27, the energies also found in the IAEA LiveChart). `gamma_sources.txt` was checked against NuDat at the same time; Na-22 511 (179.91 %), the errors of Na-22 1274.5 and Eu-152 411.1, the Th-228 chain intensities (2614.5 : 35.85 %), the Th-228 and Co-60 half-lives and the K-40 energy were corrected.

### Your own isotopes from the nuclear data (IDENT GET)

`IDENT GET 132SN 134SB ... [MIN %] [SHOW]` fetches the gamma rays of each nuclide from the IAEA LiveChart (nds.iaea.org/relnsd, the ENSDF evaluations, the same as NNDC NuDat) with curl, and writes them to `~/.genviewer_ident_lines` (or the file `GENVIEWER_IDENT_LINES` names) in the format of `gamma_sources.txt`. Only the nuclide names are sent. IDENT reads that file after your sources file; CALF MATCH and EFF do not.

- MIN keeps the gamma rays of at least that intensity per 100 decays (0.5 %); X-rays are left out. Each block has a comment with the evaluation (authors, cut-off date) and the date it was fetched.
- An isomer is its own source : 134Sb gives SB134 (0.78 s) and SB134M (10.07 s); several isomers are M1, M2 ...
- A nuclide fetched again replaces its block, the rest of the file (your edits) stays. SHOW prints the lines and writes nothing.
- No curl, no network or a nuclide the LiveChart does not know (or one without gamma rays) is an error and nothing is written.

The LiveChart is used rather than NuDat because it answers programs with a CSV table; NuDat's pages are HTML for people. The two serve the same evaluations, but for some nuclides not the same version : Th-228's half-life is 1.9125 y on NuDat and 1.9116 y on the LiveChart, Ra-224's 3.66 d and 3.6316 d.

### Fit results to a CSV file (FCSV)

`FCSV ON file.csv` makes every fit after it (FIT, GFIT, RFIT, LFIT) append one row per peak to the file, until `FCSV OFF` : for the same peak fitted in many plots or runs, in a LOOP of a command file. `FCSV ADD [file.csv]` appends the last fit once (to the open file or the one given), `FCSV` shows the state. The file reads in Python (`csv.DictReader`, pandas), ROOT (`TTree::ReadFile`) or a spreadsheet.

- The columns : time, code, plot, method, lo, hi, points, free, chi2, ndf, qfn, converged (1 or 0), peak, x, dx, e, de, fwhm, dfwhm, fwhm_e, dfwhm_e, aslo, ashi, height, area, darea, flags, bkg_model, bkg_at_x, snip_scale, dsnip_scale, step_pc, dstep_pc.
- e, de, fwhm_e and dfwhm_e are in energy with ECAL or CAL, empty without. snip_scale with SB SCALE, step_pc (the step in % of the peak height) with WOOD ON. An empty field does not apply.
- flags : at_dxmax, at_wlim, at_alim (the fit stopped at a limit), fixed_x, fixed_w, joined by |.
- bkg_model : NBC n, POINTS (FB) or SNIP (SNIP + NBC n with SB ADD).
- Numbers have up to 10 digits ; a text with a comma (a directory name) is quoted.
- A new file gets the header ; an existing one is appended to only if its first line is that header, so files of other columns are never mixed in. A failed fit writes nothing.

## Not included
- Zeroing.
- damm's other .his file editing (HOU, HGEN, HSET, HRAN, HZOT, FADD ...): use GenHMerge or ROOT macros.
- Printer plots: PRINT writes pdf, png and svg files instead.
- Text plots in the terminal.

## Code
- `PlotSource`: file, live and memory sources.
- `ViewerCommand`: the parser, symbols and expressions.
- `Buffers`: B1/B2, gain shift and crunch.
- `ViewerFit`: the damm fit.
- `Render`, `GenViewerCanvas`: the canvases and their key events.
- `Session` and `Commands*.cpp`, `Cursor.cpp`: the commands.
- `Console`: the FTXUI terminal and the main loop.
- `test/viewer_test.cpp`: ctest `GenViewer`. It runs without a terminal or display, including a stand-in GenScanor for the switch at the end of a scan.
