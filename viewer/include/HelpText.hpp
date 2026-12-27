#ifndef __GENVIEWER_HELPTEXT_HPP__
#define __GENVIEWER_HELPTEXT_HPP__

#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace Viewer {
	/// the text of H ITEM, the list of items for H alone
	inline std::string HelpFor(const std::string& item) {
		static const std::map<std::string, std::string> help = {
			{"FILE", R"(FILE - sources and files
IN   file.root      open the IN source (code N), only that file
IN   file.root ROLL with the tree rollover files file_1.root, file_2.root ... up to the first missing one
IN   host:port      a live GenScanor (IN 9090 is localhost:9090), when the scan ends GenViewer opens its output by itself
QF / RF / SF ...    the same for the sources Q, R, S (for display)
OU   file.root      output file (code O) for O1, O2, IO ... and the projections
BAN  prefix         banana file, the bananas are prefix_B<ID>.Cut.cxx (the format CutRegistry reads)
CLO  F              close F = N, O, P, Q, R, S or BAN
DFIL                the open sources
DIR  KF NAMES       the plots of KF (default N) and their IDs, LDIR logs them ; NAMES : only these, globs work (MTAS_33[0-4]0)
                    an ID is a 4 digit hash of the name, the same in every file and scan ; * : the hash was taken, the next free number
DDIR KF NAMES       with class, bins and axis ranges, DSUM KF NAMES with the count sums
LON / LOF           log everything to genviewer.log (damm.log), some commands always log
CMD  file           run the commands of file (or file.cmd)
PRINT file.pdf      the canvas to a pdf, png, svg ... file
PRINT WIN [N] file  only the active window (or window N), alone at the size of the canvas
SAVE [file] [REPL]  the screen as a command file (file.cmd, genviewer_HHMMSS.cmd without a name) : the sources, OU, BAN,
                    XYF, symbols, display settings, fit setup, LIVE and RATE, FIG and every window with its plots, view,
                    KRUD, labels, legend and XY lines ; CMD file builds it again ; REPL writes over a file there already ;
                    plots made in the session (M, P, T) and the cursor markers are not in it, SAVE says so
END / QUIT / EXIT   quit
H / HELP [ITEM]     H alone the sections, H SECTION its commands, H COMMAND that command
file codes : N IN, O OU file, P projections, Q R S, M memory buffers (M 1 = B1, M 2 = B2))"},
			{"LIVE", R"(LIVE - watching a running scan
IN host:port        connect, GenScanor listens on --port (default 9090)
LIVE N              read the live plots on the screen again every N seconds
LIVE OFF            stop
U                   read every plot on the screen again now
SNAP [kf] [IDLST]   copy plots now (SNAP alone : the plots of N on the screen, SNAP Q : of Q), file code T is then each
                    plot now minus its copy : D T Energy, DD T Raw show only what came in since, live with LIVE, and sums,
                    fits, gates and HADD work on T as on any file ; a new IN on that code drops it, at the end of a scan
                    T goes on from the output file ; SNAP OFF (or CLO T) drops it, nothing in the scan is zeroed
DSNAP               the snapshot : file code, time, age, plots and memory
RATE [kf] ID[,LO,HI[,YLO,YHI]] [MIN X]   counts/s coming into LO..HI of a live plot (YLO..YHI too on 2D, no region :
                    the whole plot ; a glob : one monitor per plot), sampled in the background, MIN X : a warning when the
                    rate stays below X for two samples ; the status line shows the rates (! low, - stopped)
RATE                the table : now, mean, min, max, since, samples, MIN, state     RATE EVERY N  sample every N s (10)
RATE OFF [ID ...]   stop all monitors, or these      (each sample reads the whole plot, as LIVE does)
DRATE [ID ...]      draw the rate of these monitors (all without IDs) against the time of day in the active window,
                    updated with each sample ; LOG, LEG, LEGL, XLAB, YLAB, TLAB and PRINT work on it
When the scan ends GenViewer waits for GenScanor to write its output (the pid of the scan on this
computer, a file that stops growing on another) and then shows the same plots from the .root file.)"},
			{"DISP", R"(DISP - 1D display
FIG  N              screen configuration 1-20 (damm's layouts, H FIG draws them), WIN N the window for the next display
D    IDLST          display, IDLST is [KF] [C] ID [C] ID ... or IDA TO IDB [INC] (the IDs in the range), names and globs (Raw_*, MTAS_33[0-4]0) work, without case (mtas_3300)
DX   IDLST          display the expand region
LIN / LOG           y scale            ST / OV   several plots stacked or overlaid
KRUD N              the active 1D window with N bins summed into one (RebinX, the title says so), KRUD alone the
                    plots' own bins ; fits and sums keep the plot's bins, the fit curves are drawn to the wider bins
LEG  [TL TR BL BR]  a legend with the names of the plots in each 1D window, in that corner (TR first), LEG OFF none
LEGL N TEXT         entry N of the active window's legend reads TEXT (#latex works), LEGL N the plot name, LEGL all
LEGM DX,DY          move the active window's legend from its corner (fractions of the window, LEGM -0.2,0 a fifth left),
                    LEGM LEFT / RIGHT / UP / DOWN [STEP] a step (0.05) that way, LEGM alone back in the corner
XLAB / YLAB TEXT    the x / y axis title of the active window (ZLAB the 2D colour axis, TLAB the title above),
                    ROOT's #latex works (E_{#gamma}), without TEXT the histogram's own (TLAB alone : no title) ; kept until the window shows another plot
CTIT X Y Z / OFF    the titles of those axes at the middle of the axis, in every window (OFF : at the end, ROOT's way)
TOFS X 1.3 Y 1.8    the axis title offsets in every window, 1 the usual distance, more is further out (OFF : the histograms' own)
DL   LO,HI          x limits (DL alone resets)      DMM LO,HI   y limits (X is automatic)
VIEW XLO,XHI        the part of the plot the active window shows now (2D : VIEW XLO,XHI,YLO,YHI), VIEW alone prints it
                    with a zoom made in the canvas
CAL  A,B,C          E = A + B x + C x^2, the energy axis is drawn on top when C = 0
COL  I,J,K          colours 1 white(black) 2 red 3 green 4 blue 5 yellow 6 magenta 7 cyan
DNOR LO,HI          normalise the plots to the counts of the first between LO and HI
SUML LO,HI / SUM IDLST   sums            GWID WID   the width of the G cursor key
FIND BIAS,FWHM      mark the peaks found on each display (NOFI off), PLON / PLOF log them
C                   cursor mode in the canvas window (H CURS)
SSI                 erase the windows
DARK / LIGHT        black background, white axes (the default) / ROOT's white background, black axes)"},
			{"2D", R"(2D - 2D display
DD   [KF] ID        display a 2D plot, DDX the expand region
XC LO,HI / YC LO,HI ranges          ZMM LO,HI   counts in one bin (ZMM alone automatic)
ZC LO,HI            minimum and maximum of the active window now (the colour axis of a 2D plot as drawn, the y of a 1D one),
                    X keeps a side automatic, ZC alone both ; every window of that kind is redrawn
ZLEV N              number of colour levels          ZINT COLR / GREY / VIRIDIS / 112 ... (ZINT lists them, ZINT INV reverses)
ZLIN / ZLOG         counts scale (default log)        ZSON / ZSOF   colour scale on/off
ZCON / ZCOL         contour lines (ROOT CONT1Z, ZLEV levels) / colour boxes (default)
DDID                what the window shows
KRUD2 N [M]         the active 2D window with N x M bins summed into one (KRUD2 N : N x N), XKRUD N only x,
                    YKRUD N only y ; alone : the plot's own bins (in x, in y) ; sums, gates and bananas use the plot's bins
Large plots are shown with bins summed (the title says so), the cursor reads the real bins.)"},
			{"CURS", R"(CURS - cursor mode (C), type the keys in the canvas window, the mouse is the cursor, Q leaves
1D (D) : , or LEFT  expand lo       . or RIGHT  expand hi     E expand    UP/DOWN (PgUp/PgDn) pan
         L H        sum region      G  sum region of GWID     S sum, centroid, fwhm (data bgd)
         A          same with the cursor height at L and H as background
         V          markers on/off  M markers on    J delete markers
         C / P      mark the x / the energy (P also adds the peak, as PK x)      / ?  readout     '  readout to the log
2D (DD): , .        expand corners  E expand    1 2 3 4  move the corner lo-left hi-left hi-right lo-right to the cursor
         Z A D M I  zero, add, delete, move, insert points of the active list      L list it
         S          store the active list as a banana (asks the ID)     R store it again with its ID
         G          read a banana from the BAN file (asks the ID)       O open the nearest banana
         F          remove the nearest banana from memory    K and from the BAN file
         B          show all bananas    T counts in the banana    P counts and x, y projections (to P)
fit (DS): P / UP    add / delete a peak      M move the nearest peak      O / UO peak off / on
         X W L H    fix position, width, lo or hi asymmetry, UX UW UL UH free them
         B / UB     add / delete a background point          [ ]  fit region      S A sums of the fit region
labels (every display) : 7 8 9  place LA7 LA8 LA9 at the cursor (upper left corner), again : take it off
         0          lock the labels of the window      = - ;  pointer line : add a point, take the last off, lock it (H LABL))"},
			{"BAN", R"(BAN - bananas (2D gates), saved as prefix_B<ID>.Cut.cxx for CutRegistry and GenTCutManipulator
BAN prefix          the banana file         ZBL  clear the bananas in memory        LBL  list them
                    (storing a banana with no BAN file asks for the prefix, an empty answer keeps it in memory)
the cursor keys of H CURS, or the same as commands on the active window :
BNZ                 zero the active list    BNA X,Y  add    BNI X,Y insert    BND X,Y delete    BNM X,Y move
BNL                 list the active list    BNS ID   store it    BNR  store it again with its ID
BNG ID              read from the BAN file  BNO ID   open into the active list
BNF ID              remove from memory      BNK ID   and from the BAN file
BNT [ID]            counts inside (no ID : the active list)     BNP [ID]  and the x, y projections
BNDEG ID,DEGR       the projection angle PJAL uses             BNB  show every banana)"},
			{"BUF", R"(BUF - buffers B1 and B2 (display them with D1 LO,HI or D M 1)
I    kf ID          input to B1          IS  and gain shift      IA kf ID,FAC  B2 = B2 + FAC B1
IO   kf ID / IDA,IDB  input and output    ISA, ISO  the combinations
O1 [name] / O2      output to the OU file (name h<NUID> without one), NUID IV, IDST N
M1 / M2 XM          multiply             C1 / C2 N  crunch      CRUN N  crunch at input
S1 / S2 [spec]      gain shift            GASP XI1,XI2,XF1,XF2,NCF  the standard gain shift
Z1 / Z2             zero                  A12 FAC  B2 = B2 + FAC B1    A21 FAC   SWAP
M2D1 FAC            B2 = FAC B2 / B1      MX12 MX21 MN12 MN21  channel by channel max / min
PR1 / PR2           list the channels     SUM1 / SUM2 LO,HI      COMP NCH  compare B1 and B2
GEN ID,KO,KX,NCH    test spectrum
SET1 / SET2 ...     set channels, ICN,YV | LO,HI,YV | LO,HI,YA,YB ; ADD1 / ADD2 the same added      MSK1 / MSK2 LO,HI,MSK
D1 / D2 LO,HI       display B1 / B2 (the same as D M 1, D M 2)
HADD kf IDI,IDO     whole 1D or 2D plots, not the buffers : IDO of the OU file becomes FO IDO + FI IDI (HADD kf IDI,IDO,FI,FO,
                    1 without them, HADD Bgd,Clean,-0.3 subtracts), an IDO not in the OU file starts as FI IDI ; the same bins
HDIV kf IDI,IDO     IDO of the OU file becomes FI IDI / IDO bin by bin (HDIV kf IDI,IDO,FI), 0 where IDO is 0
HCOP kf IDI,IDO     IDO of the OU file becomes F IDI (HCOP kf IDI,IDO,F), a new plot or one with the same bins
GSX XI1,XI2 XF1,XF2 the x gain shift of SHIF and SHAD : XI1 goes to XF1, XI2 to XF2 (axis values, F = A + B I),
                    GSY the same for y (2D plots)      GSXOF / GSYOF  no shift on that axis
SHIF kf IDI,IDO     IDO of the OU file becomes FI IDI gain shifted (SHIF kf IDI,IDO,FI) : the counts of each bin spread
                    evenly over the bins of IDO they cover after the shift (a new IDO has the bins of IDI) ; counts
                    shifted past the ends are lost and the overflows left out (it says how many)
SHAD kf IDI,IDO     the same added : IDO becomes FO IDO + FI IDI gain shifted (SHAD kf IDI,IDO,FI,FO)
HSTA                the files open and the gain shifts
                    (HCOP HADD HDIV SHIF SHAD write TH1D / TH2D, so factors and shifts keep their fractions)
SIDA / USDA         taken and ignored, ROOT plots keep their own type
channels count from 0, as in damm)"},
			{"PROJ", R"(PROJ - gates and projections of 2D plots, into B1 (S O A suffixes as for I)
GX   kf ID,LO,HI    gate on x, the y spectrum      GY  gate on y, the x spectrum
GXO  kf IDA,IDB,LO,HI  for every ID       GXS GXA GXSO GXSA GY...  shift, add, output
GYO GYS GYA GYSO GYSA   the same for gates on y
PBY  kf ID,B[,B ...]   the x spectrum of each y bin B on its own (PBY Raw,7  PBY Raw,7,12  PBY Raw 7 TO 12 [INC]),
                    to P as ID_yB (and OU), drawn at once (ST stacks them)     PBX  the y spectrum of each x bin, to P as ID_xB
PJ   kf ID,BID,DEGR projection of the counts in banana BID on the axis at DEGR degrees (0 x, 90 y)
PJO  kf IDA,IDB,BIDA,BIDB,DEGR  every banana and ID     PJS PJA PJSO PJSA
PJAL                every banana of the BAN file on its plot and angle, to P and OU)"},
			{"FIT", R"(FIT - peak fitting as in damm : gaussians with lo and hi side tails on a power series background
DS ID [ILO,IHI] / DSX ID   display for fitting (cursor keys of H CURS)
PK X,W,ASLO,ASHI    add peaks           PZOT  clear the library      PRP [XLO,XHI]  list it
BACK X1,Y1 ...      fixed background    BZOT  clear it   PRB  list it    FB / VB  fixed / variable bgd
SB [ITER N] [SMOOTH M] [DEC] [SCALE] [ADD N]   the fit background is the SNIP background of the whole plot (as SNIP,
                    2 FWHM, SMOOTH 3/4 ITER) : fixed, SCALE its size free, ADD N polynomial terms (0-3) on top ;
                    DR warns when the data beside the peaks are off it (an edge within ITER) ; FB or VB go back
SKIP I1,I2 ...      up to 4 regions left out     NBC N  background terms    WOOD ON/OFF  step under peaks
FW FWA,FWB,FWC      FWHM = FWA + FWB sqrt(x) + FWC x      WLIM FWLO,FWHI   width limits (factors ; at WLIM, a warning)
ASYM ASLO,ASHI      standard asymmetries          ALIM FALO,FAHI  their limits (at ALIM, a warning)     ECAL ECO,ECA,ECB
VX VW VALO VAHI K   K = UIND CIND ULOC CLOC FIX (default VX CIND, VW CLOC, VALO VAHI FIX)
DPX XSTEP,DXMAX     position step and limit (a peak ending there : at DXMAX, a warning)   DEL DEL  first width step
RELI X,R            fixed relative intensity of the peak nearest X     RELI ZOT / ON / OFF
FIT ID,ILO,IHI      fit (FIT ID X : the [ ] region)    GFIT  gaussians, linear bgd, at most 5 peaks
RFIT                start from the last fit           LFIT  only the linear parameters
DF [ILO,IHI]        show the fit          DC NPK  peak NPK with its residual
DFI / DPK / DPPB    show data+fit+bgd / +peaks / +peaks on bgd (GFIT always shows the peaks)   MON / MOF  peak markers
PKBASE LOW / ZERO   the peaks shown on their own start at the lowest point of the background (default) / at 0
DR                  the results           PR  the results to genviewer.log (KPPL ALL adds the channels)
FCSV ON file.csv    every fit after it (FIT GFIT RFIT LFIT) appends a row per peak, a header the first time
FCSV OFF  FCSV ADD [file.csv]  the last fit once  FCSV  the state      (a file with other columns is refused)
FSTAT               the fit setup         SAV SAX SAW SAL SAH I,J  last fit values to the library
CALF                the CALF list : the peaks of every FIT and GFIT (a peak fitted again replaces its entry), lowest x first
CALF E1,E2,...      their energies in that order (- skips a peak, CALF N=E for entry N), then E = A + B x (+ C x^2) fitted,
                    weighted by the centroid errors : A B C, chi2/ndf, each peak off in keV and sigma, its FWHM in keV ;
                    it prints CAL and ECAL lines and changes neither       CALF DEG 1 / 2  linear (default) / quadratic
CALF USE            sets CAL and ECAL to the last CALF fit        CALF DEL N ...  drop entries      CALF CLR  empty it
CALF SCALE / FREE   the offset fixed at 0 (E = B x, the scaling calibration), one peak is enough / fitted again
CALF MATCH LINES    which peak is which line : energies or sources (CO60 CS137 ...), the CALF list gets them, then CALF ;
                    GAIN LO,HI and OFFSET LO,HI limit it, TOL E the window (FWHM or 1%), SUM adds sum lines, SCALE
CALF MATCH SRC      the sources and the files they come from (gamma_sources.txt, then ~/.genviewer_sources)
CALX [kf] ID LINES  calibrates every y row (channel) of a 2D plot : finds the peaks, MATCHes, GFITs them, fits the line ;
                    DEG 2  MIN N (1000 counts)  FWHM W  X LO,HI  ROWS LO,HI  GAIN  OFFSET  TOL  SUM  SCALE  REL (plot already calibrated)
CALX                the table : A B C, chi2, worst peak in sigma, FWHM in keV, status (ok, unchecked, poor fit, outlier ...)
CALX DRAW B/A/C/SIG/FWHM [E]   against the channel   CALX SHOW N  the row in P with its peaks in CALF   CALX SET N  takes CALF
CALX DROP N / OK N / OK ALL   leave out / take a flagged row    CALX WRITE file.txt    CALX CLR
CALX XML in out     a copy of a genScan config with the good rows' Calibration (in is not changed) ; SLOTS 13 CHANNELS 16 REPL
CALW                the widths of the CALF list (energies from CALF) : damm's W = A + B sqrt(x) + C x and FWHM = sqrt(a + bE + cE^2)
CALW DEG 2|3  CALW AT E  CALW DRAW   two or three terms / the FWHM at E keV / the points and the curve
CALW USE            sets FW to the CALW width, the start width of new peaks
EFF ADD SRC ...     the CALF peaks of source SRC (CALF MATCH SRC first) : ACT A [BQ|KBQ|MBQ|NCI|UCI|MCI] [dA|dA%]
                    DATE YYYY-MM-DD MEAS YYYY-MM-DD (decay correction, HALFLIFE in the sources) LIVE T (s) [REAL T]
EFF                 the fit ln eff = sum a_i ln(E/1000)^i and the table     EFF DEG 1-5 (3)   EFF REL / ABS  relative / from activities
EFF AT E  EFF DRAW  the efficiency at E with its error / log-log plot     EFF DEL N  EFF CLR  EFF WRITE file.txt [REPL]
PEAKS [PLOT name]   the CALF peaks with the EFF curve : E, area, eff, N = area / eff (gamma rays emitted), each with its error
PEAKS REF N|E [S]   and I = S N / N_ref (S 100) for CALF entry N or the peak nearest E keV, the curve's error mostly cancels
PEAKS LIVE T        N per s (EFF ABS)          PEAKS WRITE file.txt [REPL]  the last table
IDENT [PLOT name]   which sources the CALF peaks could be : the lines within 3 sigma (sqrt(dE^2 + dline^2 + TOL^2)) of each,
                    the sources ranked (lines seen, strong lines missing, with EFF the areas against the intensities),
                    escapes and sums of the lines seen ; the lines of gamma_sources.txt, background_lines.txt, yours
IDENT FIND          the FIND marks of the active window instead   IDENT TOL keV (FWHM / 6)  ONLY SRC,...  NOESC
IDENT DRAW          a label on each peak      IDENT WRITE file.txt [REPL]      IDENT LIB file / CLR  more lines (same format)
IDENT GET NUC ... [MIN %] [SHOW]  the gamma rays (MIN 0.5 %) of 132SN 134SB ... from the IAEA LiveChart (ENSDF, curl, only the
                    names are sent) to ~/.genviewer_ident_lines (GENVIEWER_IDENT_LINES), isomers as SB134M ; SHOW : not written
DRIFT [kf] ID PEAK X   a peak through the time axis (y) of a 2D plot : slices of MIN 500 counts (SLICE N : N bins),
                    each fitted, factor = REF / x ; PEAK2 X2 (gain and offset)  WIN LO,HI  FWHM W  REF E [E2] | FIRST | ALL
                    TRACK (the window follows the peak)  X (the time on x)
DRIFT               the table (ok, low counts, fit failed, jump)     DRIFT DRAW FACTOR / X / FWHM  against the time
DRIFT SHOW N        slice N in P      DRIFT DROP N / OK N      DRIFT WRITE file.txt [REPL]      DRIFT CLR
DRIFT FIX           the good slices summed corrected (P ID_fixed) and as they are (P ID_sum), the FWHM of both
MFIT IDS ILO,IHI    the fit setup (library peaks, background, widths) on each plot : IDS as D takes them (3 to 40, MTAS_32*) ;
                    GFIT|FIT|LFIT (the last fit's by default)  TRACK (the library follows the top)  MIN N (100 counts)
MFIT                the table : x, E, FWHM, area of each peak, chi2/ndf, status (ok, empty, no peak, pinned, poor fit ...)
MFIT DRAW X|E|FWHM|AREA|CHI|STEP [N] [REL]  peak N against the plot, REL / the first    MFIT SHOW N  that plot fitted again
MFIT DROP N  MFIT CLR  MFIT WRITE file.txt [REPL]
DECAY ID LO,HI [MODEL 1|2|PD|PDN]   half-lives of a time spectrum, Poisson likelihood (chi2 for rates) ; 1 : one decay + B,
                    2 : two, PD : parent and daughter T2, PDN : + beta-n daughter T3 with PN ; T V, T2 V, T3 V, PN V start values,
                    FIX T2 V, LIM T LO,HI, BKG FREE|FIX B|LO,HI, MINOS, UNIT s|ms|min|h, CHI2
DECAY               the last fit again       DECAY DRAW [RES]  the fit and its parts over the plot, RES the residuals in sigma
DECAY WRITE file.txt [REPL]
DGATE IDS LO,HI [opts]  one DECAY per time plot of IDS (as D takes them), the DECAY options for each
DGATE kf ID GATE LO,HI [BG LO,HI [LO,HI]] ... TIME LO,HI [YE] [JOINT]  gates on the energy (x, YE : y) of energy-time
                    BG : its time spectrum, scaled by the widths, fitted with the gate (its noise in the errors, Poisson kept)
DGATE               the table, the weighted mean of T, the gates 3 sigma off      DGATE JOINT  one fit, T shared
DGATE SHOW N  DGATE DRAW  DGATE DROP N  DGATE CLR  DGATE WRITE file.txt [REPL]   gate N's fit (to B1) / T of each gate
SNIP [kf] ID [LO,HI] [ITER N] [SMOOTH M] [DEC]   the SNIP background (as FIND) into B2, the plot less it into B1 ; the counts
                    in LO,HI ; ITER : the largest window in bins (2 FWHM from FW), SMOOTH : bins averaged first (3/4 ITER,
                    1 is none : SNIP alone is low on noisy counts) ; DEC windows large to small
SNIP DRAW           the plot with its SNIP background again
SET- SETW SETL SETH X1,X2 [values]       set width / asymmetries of the peaks in X1..X2
Intensities and background are linear, positions, widths and tails are searched with Minuit2.)"},
			{"LABL", R"(LABL - labels, pointer lines, XY lines and axes (damm 170, 175), on the active window
LA7 LA8 LA9 TEXT    add a line to label block 7, 8 or 9 (10 lines at most, #latex works : ^{137}Cs)
LAZ7 LAZ8 LAZ9      clear that block (a placed label not locked goes too)
LAL                 list the three blocks
LAC  KOL            the colour of the labels and pointer lines placed next : WHIT RED GREE BLUE RG RB GB, or COL's 1-7
LAP  N X,Y          place block N with its upper left corner at X,Y (as the 7 8 9 cursor keys), LAP N takes it off,
                    LAP 0 locks the window's labels (they keep their text, LA7 ... can then be used for new ones)
LAV  X1,Y1,X2,Y2    a pointer line through the points (more pairs : more points)
LAJ                 take every label and pointer line off the active window
XYF  file           read XY sets : a line XYDATA ID [XLEN YLEN], then X Y lines, the next XYDATA ... (; or # comments)
XYI                 list the XY sets
XYD  ID ...         draw the sets as lines over the active window (IDA TO IDB [INC]), the ID next to them ;
                    the same ID again takes it off, XYD alone the IDs before ; XLEN puts x = 0..XLEN over the plot's
                    x axis, YLEN y = 0..YLEN over the y axis of a 2D plot (damm's histogram length), else the axis values
XYP  ID ...         the same with the points marked
XYC  KOL            the colour of the XY lines drawn next (as LAC)
AXON / AXOF [N ...] draw / leave out the axes of the active window (or windows N), kept for its next plots
cursor keys (H CURS) : 7 8 9 place / take off a block at the cursor, 0 locks, = - ; add a point, take it off, lock the line
Labels, pointer lines and XY lines stay through redraws, zooms, LIVE and PRINT, and go when the window shows another plot.)"},
			{"SYM", R"(SYM - symbols and loops
SYM=EXPR            define a symbol (+ - * / and parentheses), DSYM shows them, LSYM logs, ZSYM clears
LOOP N ... ENDL     repeat the lines N times (nested loops work), KILL stops
FIL"I".root         the value of I in a file name
WAIT MS             wait (at most 60000 ms)    WO  wait for RETURN)"},
		};
		if (item.empty()) {
			return "GenViewer, damm for genScan. H SECTION for the commands of, H COMMAND (H FIG, H ZC) for one command\n"
			       "  FILE  sources, output, directories     LIVE  watching a scan\n"
			       "  DISP  1D display                       2D    2D display\n"
			       "  CURS  cursor mode keys                 BAN   bananas\n"
			       "  BUF   buffers B1 and B2                PROJ  gates and projections\n"
			       "  FIT   peak fitting                     SYM   symbols, loops, command files\n"
			       "  LABL  labels, XY lines, axes\n"
			       "Commands and lists are split at blanks , ( and ), ; starts a comment, case does not matter.\n"
			       "Tab completes commands, file paths (IN QF RF SF OU BAN CMD PRINT XYF) and plot names, UP and DOWN (ctrl-p, ctrl-n) step through the\n"
			       "history, with text typed only the commands starting with it (GF then UP : the last GFIT), ctrl-r searches it.\n"
			       "Option (alt) or ctrl + LEFT / RIGHT skip a word, option (alt) + BACKSPACE or ctrl-w delete the word before the cursor, alt-d the one after it.\n"
			       "ctrl-a / ctrl-e start / end of the line, ctrl-b / ctrl-f a character back / on, ctrl-d deletes the character under the cursor,\n"
			       "ctrl-k deletes to the end of the line, ctrl-y puts back what ctrl-k, ctrl-u, ctrl-w or alt-d deleted, alt-. the last word of the\n"
			       "command before (again : of older ones), ctrl-l clears the output, ctrl-c drops the line (END quits), ctrl-z suspends (fg).";
		}
		auto it = help.find(item);
		if (it != help.end()) {
			return it->second;
		}
		// a command : the lines that start with it (and the indented lines going on from them),
		// then the lines that name it further along, each with its section
		auto words = [](const std::string& text) {
			std::vector<std::string> out;
			std::string word;
			for (char c : text + " ") {
				if (std::isalnum(static_cast<unsigned char>(c)) or c == '_' or c == '-') {
					word += c;
				} else {
					if (not word.empty()) {
						out.push_back(word);
					}
					word.clear();
				}
			}
			return out;
		};
		auto has = [&](const std::string& text) {
			for (const auto& w : words(text)) {
				if (w == item) {
					return true;
				}
			}
			return false;
		};
		std::string own, also;
		// the cursor keys are keys, not commands : that section only when no command has the name
		for (int pass = 0; pass < 2 and own.empty() and also.empty(); ++pass)
		for (const auto& [key, text] : help) {
			if ((key == "CURS") != (pass == 1)) {
				continue;
			}
			std::istringstream lines(text);
			std::string line;
			bool first = true, going = false;
			while (std::getline(lines, line)) {
				if (first) {
					// the section heading
					first = false;
					continue;
				}
				const bool indented = not line.empty() and (line[0] == ' ' or line[0] == '\t');
				if (going and indented) {
					own += line + "\n";
					continue;
				}
				going = false;
				// the command column is the first 20 characters
				if (not indented and has(line.substr(0, 20))) {
					own += line + "   [H " + key + "]\n";
					going = true;
				} else if (has(line)) {
					also += "  " + line + "   [H " + key + "]\n";
				}
			}
		}
		// the commands that have more to say than a line
		static const std::map<std::string, std::string> more = {
			{"FIG", R"(
Default screen FIG ID's & associated configurations ........................

 1-[]     2-[][]   3-[][]   4-[][]   5-[][]   6-[][]   7-[][]   8-[][]
                     []       [][]     []       [][]     []       [][]
                                       []       [][]     []       [][]
                                                         []       [][]

 9-[][]  10-[][]  11-[--]  12-[--]  13-[--]  14-[--]  15-[][][]
   []       [][]              [--]     [--]     [--]     [][][]
   []       [][]                       [--]     [--]     [][][]
   []       [][]                                [--]     [][][]
   []       [][]                                         [][][]

16-[2D]  17-[2D]  18-[2D]  19-[2D]  20-[][][][]
                                       [][][][]
                                       [][][][]
                                       [][][][]
                                       [][][][]
)"}};
		if (auto extra = more.find(item); extra != more.end()) {
			own += extra->second;
		}
		if (not own.empty() or not also.empty()) {
			std::string out = own;
			if (not also.empty()) {
				out += (own.empty() ? std::string("") : std::string("also in :\n")) + also;
			}
			out.pop_back();
			return out;
		}
		for (const auto& [key, text] : help) {
			if (key.rfind(item, 0) == 0) {
				return text;
			}
		}
		return "no help on " + item + ", H lists the sections";
	}
} // namespace Viewer

#endif
