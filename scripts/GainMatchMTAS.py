#!@Python3_EXECUTABLE@
import yaml
import numpy as np
import argparse
import subprocess
import os
import sys

def GetNamedValue(file: str,key: str):
    full_command = ["GenKeyPrint","-i",f"{file}","-k",f"{key}"]
    result = subprocess.run(full_command,capture_output=True)

    return int(result.stdout.decode())

def AddBound(cmd: list,bounds: list,name: str):
    cmd.append("-b")
    cmd.append(f"{name}:{bounds[0]}:{bounds[1]}")

def AddProjectionIndex(cmd: list,idx: int):
    cmd.append("-p")
    cmd.append(f"{idx}")

def LocatePeakCommand(file: str,data: str,indices: list,yfile: str,length: int,sigma: int,significance: float,search_range):
    # -m 0 keeps every candidate in the range, the selection against the expected position is done in SelectPeak
    cmd = ["GenPeakLocator","-i",f"{file}","-d",f"{data}","-n","2","-l",f"{length}","-s",f"{sigma}","-k",f"{significance}","-m","0","-o",f"{yfile}"]
    if search_range is not None:
        cmd += ["-r",f"{search_range[0]}:{search_range[1]}"]
    for idx in indices:
        AddProjectionIndex(cmd,idx)
    return cmd

def LocateCandidates(file: str,data: str,indices: list,prefix: str,length: int,sigma: int,significance: float,search_range):
    """
    Find every peak candidate inside search_range for each projection with GenPeakLocator (SNIP + CFAR).
    Projections without any candidate are retried alone with a lower significance, then a wider sigma.
    Returns a dict idx -> list of candidates (dicts with Energy, FWHM, Significance), or None if GenPeakLocator itself fails.
    Projections that never find a candidate map to an empty list.
    """
    results = {idx: [] for idx in indices}
    remaining = list(indices)
    attempts = []
    for k in [significance, 0.8*significance, 0.6*significance]:
        attempts.append((max(k,2.0),sigma))
    attempts.append((max(0.6*significance,2.0),int(sigma*1.5)))
    attempts.append((max(0.6*significance,2.0),int(sigma*2.0)))

    for attempt,(k,s) in enumerate(attempts):
        if len(remaining) == 0:
            break
        yfile = f"{prefix}.yaml" if attempt == 0 else f"{prefix}_retry{attempt}.yaml"
        if os.path.exists(yfile):
            os.remove(yfile)
        cmd = LocatePeakCommand(file,data,remaining,yfile,length,s,k,search_range)
        result = subprocess.run(cmd,capture_output=True)
        # exit code 2 means the yaml was written but nothing was found anywhere
        if result.returncode not in (0,2) or not os.path.exists(yfile):
            print(f"GenPeakLocator failed (exit {result.returncode}) : {' '.join(cmd)}")
            print(result.stdout.decode())
            return None

        with open(yfile,'r') as f:
            y = yaml.safe_load(f)
        if attempt > 0:
            os.remove(yfile)

        still_bad = []
        for idx,pk in zip(remaining,y['Peaks']):
            locs = pk['Locations']
            if pk.get('Status','OK') == 'OK' and len(locs) > 0:
                results[idx] = [{'Energy': l['Energy'],'FWHM': l.get('FWHM',0.0),'Significance': l.get('Significance',0.0)} for l in locs]
            else:
                still_bad.append(idx)
        if len(still_bad) > 0:
            print(f"{prefix}: no peak found for projections {still_bad} with significance {k:.1f} sigma {s}, retrying")
        remaining = still_bad

    return results

# windows (as gain factors around the expected position) tried, in order, before the full --search-window
SEARCH_TIERS = [1.25,1.6]
# allowed FWHM/centroid of a candidate relative to the ring median of the picks
WIDTH_LIMITS = [0.4,2.5]

def SearchRange(target: float,window: float):
    return [target/window,target*window]

def SelectPeak(cands: list,target: float,window: float,user_range: bool):
    """
    Pick the most significant candidate in the tightest window around the expected position that has one.
    Returns (candidate, window factor used) or (None, None). With a user supplied --search-range the most
    significant candidate in that range is used (window reported as 0).
    """
    if len(cands) == 0:
        return None,None
    if user_range:
        return max(cands,key=lambda c: c['Significance']),0.0
    tiers = [t for t in SEARCH_TIERS if t < window] + [window]
    for t in tiers:
        inside = [c for c in cands if abs(np.log(c['Energy']/target)) <= np.log(t)]
        if len(inside) > 0:
            return max(inside,key=lambda c: c['Significance']),t
    return None,None

def PartnerName(name: str):
    """C1F <-> C1B, the other PMT on the same crystal"""
    return name[:-1] + ('B' if name[-1] == 'F' else 'F')

def CheckRing(names: dict,indices: list,cands: dict,picks: dict,tol: float):
    """
    Compare every pick against the ring median and its front/back partner (same crystal).
    A pick further than tol (fractional gain) from the ring median is:
      CRYSTAL  : kept, its partner agrees with it and is off the median the same way (crystal level effect, e.g. wet)
      REPICK   : replaced by the most significant candidate within tol of the ring median
      OUTLIER  : kept, nothing near the ring median, needs a human look
    Modifies picks in place and returns (ring median, dict idx -> flag string).
    """
    energies = [picks[idx]['Energy'] for idx in indices if picks.get(idx) is not None]
    flags = {idx: '' for idx in indices}
    if len(energies) == 0:
        return None,flags
    med = float(np.median(energies))
    lt = np.log(1.0+tol)
    by_name = {names[idx]: idx for idx in indices}
    initial = {idx: (picks[idx]['Energy'] if picks.get(idx) is not None else None) for idx in indices}
    for idx in indices:
        e = initial[idx]
        if e is None:
            flags[idx] = 'NOPEAK'
            continue
        if abs(np.log(e/med)) <= lt:
            continue
        pidx = by_name.get(PartnerName(names[idx]))
        pe = initial.get(pidx) if pidx is not None else None
        if pe is not None and abs(np.log(e/pe)) <= lt and abs(np.log(pe/med)) > lt:
            flags[idx] = 'CRYSTAL'
            continue
        alt = [c for c in cands[idx] if abs(np.log(c['Energy']/med)) <= lt]
        if len(alt) > 0:
            best = max(alt,key=lambda c: c['Significance'])
            flags[idx] = f"REPICK({e:.0f})"
            picks[idx] = best
        else:
            flags[idx] = 'OUTLIER'
    return med,flags

def LocateRing(file: str,data: str,ring: str,indices: list,names: dict,target: float,scale: float,args):
    """locate, select and consistency check the peaks of one ring, returns a list of row dicts in index order or None"""
    length = max(1,int(round(args.search_length*scale)))
    sigma = max(1,int(round(args.search_sigma*scale)))
    user_range = args.search_range is not None
    srange = args.search_range if user_range else SearchRange(target,args.search_window)
    cands = LocateCandidates(file,data,indices,f"{ring}Peaks",length,sigma,args.search_significance,srange)
    if cands is None:
        return None
    picks = {}
    tiers = {}
    for idx in indices:
        picks[idx],tiers[idx] = SelectPeak(cands[idx],target,args.search_window,user_range)
    # the real line has about the same relative width (resolution) in every PMT of a ring, drop candidates that are
    # much broader (continuum humps) or narrower (spikes) than the ring median and select again
    widths = [p['FWHM']/p['Energy'] for p in picks.values() if p is not None and p['FWHM'] > 0.0]
    width_flags = set()
    if len(widths) > 0:
        mrel = float(np.median(widths))
        def sane(c):
            return c['FWHM'] > 0.0 and WIDTH_LIMITS[0]*mrel <= c['FWHM']/c['Energy'] <= WIDTH_LIMITS[1]*mrel
        for idx in indices:
            kept = [c for c in cands[idx] if sane(c)]
            if len(kept) > 0:
                cands[idx] = kept
                picks[idx],tiers[idx] = SelectPeak(kept,target,args.search_window,user_range)
            elif picks[idx] is not None:
                width_flags.add(idx)
    med,flags = CheckRing(names,indices,cands,picks,args.consistency_tol)
    for idx in width_flags:
        flags[idx] = (flags[idx] + ' WIDTH').strip()
    rows = []
    for idx in indices:
        p = picks[idx]
        rows.append({'ring': ring,'idx': idx,'name': names[idx],'target': target,'pick': p,'window': tiers[idx],
                     'ncand': len(cands[idx]),'median': med,'flag': flags[idx],'fit': None})
    return rows

def PrintSummary(rows: list,tol: float):
    """one line per PMT for the human double check"""
    by_name = {r['name']: r for r in rows}
    print(f"{'ring':<7}{'proj':>5}{'PMT':>5}{'target':>9}{'located':>9}{'signif':>8}{'FWHM':>7}{'window':>7}{'/ring':>7}{'/F-B':>7}{'fit':>9}{'fit/tgt':>8}  flags")
    for r in rows:
        p = r['pick']
        loc = f"{p['Energy']:9.1f}" if p else f"{'--':>9}"
        sig = f"{p['Significance']:8.1f}" if p else f"{'--':>8}"
        fw = f"{p['FWHM']:7.1f}" if p else f"{'--':>7}"
        win = f"{r['window']:7.2f}" if r['window'] is not None else f"{'--':>7}"
        ring = f"{p['Energy']/r['median']:7.3f}" if p and r['median'] else f"{'--':>7}"
        partner = by_name.get(PartnerName(r['name']))
        mine = r['fit'] if r['fit'] is not None else (p['Energy'] if p else None)
        theirs = None
        if partner is not None:
            theirs = partner['fit'] if partner['fit'] is not None else (partner['pick']['Energy'] if partner['pick'] else None)
        fb = f"{mine/theirs:7.3f}" if mine and theirs else f"{'--':>7}"
        fit = f"{r['fit']:9.1f}" if r['fit'] is not None else f"{'--':>9}"
        ft = f"{r['fit']/r['target']:8.3f}" if r['fit'] is not None else f"{'--':>8}"
        flags = r['flag']
        if r['fit'] is not None and abs(np.log(mine/theirs if theirs else 1.0)) > np.log(1.0+tol):
            flags = (flags + ' F-B').strip()
        print(f"{r['ring']:<7}{r['idx']:>5}{r['name']:>5}{r['target']:9.1f}{loc}{sig}{fw}{win}{ring}{fb}{fit}{ft}  {flags}")

def SigmaBoundsFromFWHM(sigma: list,fwhm: float):
    """narrow the global sigma bounds around the located peak width, falling back to the global bounds"""
    if fwhm is None or fwhm <= 0.0:
        return list(sigma)
    s = fwhm/2.3548
    low = max(sigma[0],0.5*s)
    high = min(sigma[1],2.0*s)
    if low >= high:
        return list(sigma)
    return [low,high]
            
def DoSingleFit(file: str,data: str,idx: int,prefix: str,area: list,compton: list,pk: float,sigma: list,slope: list,offset: list,r: list,nfails: int):
    #for a good 1460, usually fit from 1200 to 1650
    #let's just try 10% left and right to begin with
    fit_range = []
    if pk < 500:
        fit_range = [0.95*pk,1.05*pk]
    elif pk >= 500 and pk < 1000:
        fit_range = [0.92*pk,1.08*pk]
    elif pk >= 1000 and pk < 2000:
        fit_range = [0.87*pk,1.13*pk]
    elif pk >= 2000 and pk < 3000:
        fit_range = [0.84*pk,1.16*pk]
    elif pk >= 3000 and pk < 4000:
        fit_range = [0.81*pk,1.19*pk]
    elif pk >= 5000  and pk < 6000:
        fit_range = [0.79*pk,1.22*pk]
    else:
        fit_range = [0.8*pk,1.2*pk]

    yfile = f"{prefix}_{idx}Report.yaml"

    currfails = 0
    while True:
        full_command = ["GenPeakFit","-m","2","-d",f"{data}","-l",f"{fit_range[0]}","-u",f"{fit_range[1]}","-o",f"{prefix}_{idx}","-i",f"{file}"]
        full_command.append("-p")
        full_command.append(f"{idx}")
        AddBound(full_command,area,"Area")
        AddBound(full_command,compton,"ComptonArea")
        AddBound(full_command,fit_range,"Mean")
        AddBound(full_command,sigma,"Sigma")
        AddBound(full_command,slope,"BkgSlope")
        AddBound(full_command,offset,"BkgOffset")
        result = subprocess.run(full_command,capture_output=True)
        if result.stdout:
            print(result.stdout.decode())

        with open(yfile,'r') as f:
            y = yaml.safe_load(f)

        red_chi2 = y['FitResults'][0]['ReducedChi2']
        lower_chi2 = 0.5
        upper_chi2 = 2
        if red_chi2 < lower_chi2 or red_chi2 > upper_chi2:
            currfails += 1
            print(f"projection: {idx} has issues fitting ReducedChi2: {red_chi2}, trying again")
            if currfails > nfails:
                print(f"projection: {idx} has exceeded acceptable number of fails")
                print(f"Bailing now on it, not changing the voltage")
                r.append(None)
                return
            fit_compton = y['FitResults'][0]['Values']['ComptonArea']
            if abs(fit_compton-compton[0]) < 1.0e-3:
                compton[0] *= 1.1
                print(f"raising ComptonArea lower bound to {compton[0]}")
                continue
            elif abs(fit_compton-compton[1]) < 1.0e-3:
                compton[1] *= 0.9
                print(f"lowering ComptonArea lower bound to {compton[1]}")
                continue
            else:
                fit_range = [0.97*fit_range[0],1.03*fit_range[1]]
                print(f"expanding fit range to [{fit_range[0]},{fit_range[1]}]")
                continue
        else:
            r.append(y['FitResults'][0]['Values']['Mean'])
            return

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Script to generate fits and update the voltage file for MTAS',\
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('--area',type=float,nargs=2,default=[1.0,1.0e7],help='bounds for the Area')
    parser.add_argument('--compton-area',type=float,nargs=2,default=[1.0,1.0e7],help='bounds for the Area of the Compton')
    parser.add_argument('--sigma',type=float,nargs=2,default=[1.0,150.0],help='bounds for the sigma')
    parser.add_argument('--bkg-slope',type=float,nargs=2,default=[-10.0,0.0],help='bounds for the bkg slope')
    parser.add_argument('--bkg-offset',type=float,nargs=2,default=[1.0,1.0e3],help='bounds for the bkg offset')

    parser.add_argument('--chan-per-volt',type=int,default=10,help='number of channels per volt')
    parser.add_argument('--volt-delta-limit',type=int,default=50,help='maxmium voltage allowed to change, if exceed move by half')
    parser.add_argument('--num-fails',type=int,default=5,help='how many fails are allowed on a fit before it bails')
    #parser.add_argument('--imo-volt-limit',type=float,default=1450.0,help='upper limit for inner, middle, outer pmts')
    #parser.add_argument('--c-volt-limit',type=float,default=1250.0,help='upper limit for center pmts')

    parser.add_argument('-d','--data',type=str,default='Raw',help='2D histogram used to project the individual portions out of')
    parser.add_argument('-f','--facility',type=str,required=True,help='facility configuration FRIB/ANL')
    parser.add_argument('-l','--search-length',type=int,default=100,help='SNIP background length in bins (~ the full width of the peak) used in determining the peak location')
    parser.add_argument('-o','--output',type=str,default='updated.ssv',help='name of the outputfile')
    parser.add_argument('-p','--peak',type=float,default=1460.820,help='peak centroid used to determine the calibration factor')
    parser.add_argument('--center-peak',type=float,default=None,help='target channel for the center crystals, only needed when they are matched at a different gain than the rings (e.g. 2921.64 for 0.5 keV/ch), defaults to --peak')
    parser.add_argument('-r','--root-file',type=str,required=True,help='name of the root file we need to fit and rip apart')
    parser.add_argument('-s','--search-sigma',type=int,default=50,help='rough sigma in bins of the peak, used as the CFAR window width in peak location')
    parser.add_argument('-k','--search-significance',type=float,default=5.0,help='number of noise sigmas a peak must exceed in peak location, lowered automatically on retries')
    parser.add_argument('--search-range',type=float,nargs=2,default=None,help='only search for the peak within [low,high] (raw channels) for every ring, overrides --search-window')
    parser.add_argument('--search-window',type=float,default=3.0,help='largest gain factor away from the target to search, the tightest of x1.25, x1.6 and this with a candidate is used')
    parser.add_argument('--consistency-tol',type=float,default=0.15,help='fractional gain difference from the ring median before a pick is checked against its front/back partner and re-picked')
    parser.add_argument('--locate-only',action='store_true',help='only locate the peaks and print the summary table, no fits or voltage changes')
    parser.add_argument('-v','--volt-file',type=str,required=True,help='name of the voltage file we need to update')

    args = parser.parse_args()
 
    #do this after parsing args so that help still works
    if "GENSCANSYS" not in os.environ:
        print("Error GENSCANSYS not in environment, bailing now!!!!")
        sys.exit(1)

    #these will be needed if we ever swap to pixie-32
    #or if we do messed up things with MTAS 
    #also causes a fault if genscan isn't in the path
    num_crates = GetNamedValue(args.root_file,'MAX_CRATES')
    num_cards_per_crate = GetNamedValue(args.root_file,'MAX_CARDS_PER_CRATE')
    num_channels_per_board = GetNamedValue(args.root_file,'MAX_CHANNELS_PER_BOARD')

    his_uid_map = { 0 :   'u0',  1:  'u1',   2:   'u2',  3:  'u3',   4:   'u4',   5:  'u5',
                        6 :   'u6',  7:  'u7',   8:   'u8',  9:  'u9',  10:  'u10',  11:  'u11',
                        12:  'u12', 13:  'u13', 14:  'u14', 15: 'u15',  16: 'u100',  17: 'u101',
                        18: 'u102', 19: 'u103', 20: 'u104', 21: 'u105', 22: 'u106',  23: 'u107',
                        24: 'u108', 25: 'u109', 26: 'u110', 27: 'u111', 28: 'u112',  29: 'u113',
                        30: 'u114', 31: 'u115', 32: 'u200', 33: 'u201', 34: 'u202',  35: 'u203',
                        36: 'u204', 37: 'u205', 38: 'u206', 39: 'u207', 40: 'u208',  41: 'u209',
                        42: 'u210', 43: 'u211', 44: 'u212', 45: 'u213', 46: 'u214',  47: 'u215'
                       }
        
    pmt_uid_map = { 
                       'C1F':   'u0', 'C1B':  'u1', 
                       'C2F':   'u2', 'C2B':  'u3',
                       'C3F':   'u4', 'C3B':  'u5',
                       'C4F':   'u6', 'C4B':  'u7',
                       'C5F':   'u8', 'C5B':  'u9',
                       'C6F':  'u10', 'C6B':  'u11',
                       'I1F':  'u12', 'I1B':  'u13', 
                       'I2F':  'u14', 'I2B':  'u15',
                       'I3F': 'u100', 'I3B': 'u101',
                       'I4F': 'u102', 'I4B': 'u103',
                       'I5F': 'u104', 'I5B': 'u105',
                       'I6F': 'u106', 'I6B': 'u107',
                       'M1F': 'u108', 'M1B': 'u109', 
                       'M2F': 'u110', 'M2B': 'u111',
                       'M3F': 'u112', 'M3B': 'u113',
                       'M4F': 'u114', 'M4B': 'u115',
                       'M5F': 'u200', 'M5B': 'u201',
                       'M6F': 'u202', 'M6B': 'u203',
                       'O1F': 'u204', 'O1B': 'u205', 
                       'O2F': 'u206', 'O2B': 'u207',
                       'O3F': 'u208', 'O3B': 'u209',
                       'O4F': 'u210', 'O4B': 'u211',
                       'O5F': 'u212', 'O5B': 'u213',
                       'O6F': 'u214', 'O6B': 'u215'
                       }

    reverse_pmt_uid_map = dict()
    for k,v in pmt_uid_map.items():
        reverse_pmt_uid_map[v] = k

    center_indices = []
    inner_indices = []
    middle_indices = []
    outer_indices = []

    if args.facility.upper() == 'FRIB': 
        center_indices = list(range(33,33+12))
        inner_indices = list(range(center_indices[-1]+1,center_indices[-1]+1+12))
        middle_indices = list(range(inner_indices[-1]+1,inner_indices[-1]+1+12))
        outer_indices = list(range(middle_indices[-1]+1,middle_indices[-1]+1+12))
    elif args.facility.upper() == 'ANL':
        center_indices = list(range(1,1+12))
        inner_indices = list(range(center_indices[-1]+1,center_indices[-1]+1+12))
        middle_indices = list(range(inner_indices[-1]+1,inner_indices[-1]+1+12))
        outer_indices = list(range(middle_indices[-1]+1,middle_indices[-1]+1+12))
    elif args.facility.upper() == 'ANL2026':
        center_indices = list(range(17,17+12))
        inner_indices = list(range(center_indices[-1]+1,center_indices[-1]+1+12))
        middle_indices = list(range(inner_indices[-1]+1,inner_indices[-1]+1+12))
        outer_indices = list(range(middle_indices[-1]+1,middle_indices[-1]+1+12))
    else:
        sys.exit(1)

    center_peak = args.center_peak if args.center_peak is not None else args.peak
    rings = [('Center',center_indices,center_peak),('Inner',inner_indices,args.peak),
             ('Middle',middle_indices,args.peak),('Outer',outer_indices,args.peak)]
    names = {}
    for _,indices,_ in rings:
        for idx in indices:
            names[idx] = reverse_pmt_uid_map[his_uid_map[idx-center_indices[0]]]

    rows = []
    for ring,indices,target in rings:
        # --search-length/--search-sigma are given at the --peak gain, scale them with the expected position
        # (e.g. the center at 0.5 keV/ch has its peak twice as wide in channels)
        r = LocateRing(args.root_file,args.data,ring,indices,names,target,target/args.peak,args)
        if r is None:
            sys.exit(1)
        rows += r

    print("Located peaks (window: gain factor around the target the pick came from; /ring, /F-B: ratio to ring median, to same crystal partner):")
    PrintSummary(rows,args.consistency_tol)
    missing = [row['idx'] for row in rows if row['pick'] is None]
    if len(missing) > 0:
        print(f"unable to find any peaks for projections: {missing}")
        sys.exit(1)
    if args.locate_only:
        sys.exit(0)

    for row in rows:
        fitres = []
        DoSingleFit(args.root_file,args.data,row['idx'],row['ring'],args.area,args.compton_area,row['pick']['Energy'],SigmaBoundsFromFWHM(args.sigma,row['pick']['FWHM']),args.bkg_slope,args.bkg_offset,fitres,args.num_fails)
        row['fit'] = fitres[0]

    failed_indices = [row['idx'] for row in rows if row['fit'] is None]

    deltas = {}
    for row in rows:
        # a failed fit leaves the voltage alone
        pk = row['fit'] if row['fit'] is not None else row['target']
        delta = (row['target'] - pk)/args.chan_per_volt
        if abs(delta) > args.volt_delta_limit:
            delta /= 2.0
            print(f"{row['ring']} PMT: {row['idx']} exceeded delta limit [{args.volt_delta_limit}], reducing it to {delta}")
        else:
            print(f"{row['ring']} PMT: {row['idx']} within delta limit [{args.volt_delta_limit}], shifting it by {delta}")
        deltas[row['idx']] = delta

    print("Fit results:")
    PrintSummary(rows,args.consistency_tol)

    hadd_command = ["hadd","-f","CompleteFit.root"]
    yfiles = []
    for idx in center_indices:
        hadd_command.append(f"Center_{idx}.root")
        yfiles.append(f"Center_{idx}Report.yaml")
    for idx in inner_indices:
        hadd_command.append(f"Inner_{idx}.root")
        yfiles.append(f"Inner_{idx}Report.yaml")
    for idx in middle_indices:
        hadd_command.append(f"Middle_{idx}.root")
        yfiles.append(f"Middle_{idx}Report.yaml")
    for idx in outer_indices:
        hadd_command.append(f"Outer_{idx}.root")
        yfiles.append(f"Outer_{idx}Report.yaml")
    
    result = subprocess.run(hadd_command,capture_output=True)
    if result.stdout:
        print(result.stdout.decode())

    for f in hadd_command[3:]:
        cmd = ["rm","-f",f"{f}"]
        result = subprocess.run(cmd,capture_output=True)
        if result.stdout:
            print(result.stdout.decode())

    print('To view total result run the following command root \"$GENSCANSYS/scripts/DumpAllDrawable.cxx(\\\"CompleteFit.root\\\",\\\"^.*_proj_x[0-9]{1,2}$\\\",\\\"\\\",1.0,4000.0)\"')
    if len(failed_indices) > 0 :
        print(f'These are the following indices that failed to fit: {failed_indices}')
        print(f'it is likely that they are well within the fit and are just wet crystals which we have too')
        print(f'tight of a reduced chi2 bound on')
        print(f'Fit them with the following commands:')
        for idx in failed_indices:
            print(f'GenPeakFit -m 2 -p {idx} -l 1300.0 -u 1600.0 -i {args.root_file} -b "Mean:1400.0:1500.0" -b "Area:0.0:1.0e6" -b "Sigma:1.0:100.0" -b "ComptonArea:0.0:1.0e6" -b "BkgSlop:-10.0:0.0" -b "BkgOffset:0.0:1.0e6"')

    total_y = ""
    for idx,f in enumerate(yfiles):
        if idx == 0:
            cmd = ["cat",f"{f}"]
        else:
            cmd = ["tail","-n","+9",f"{f}"]
        result = subprocess.run(cmd,capture_output=True)
        total_y += result.stdout.decode()
        cmd = ["rm","-f",f"{f}"]
        result = subprocess.run(cmd,capture_output=True)
        if result.stdout:
            print(result.stdout.decode())

    with open('CompleteFitReport.yaml','w') as f:
        f.write(total_y)

    yesno = None
    while yesno not in ['Y','y','N','n']:
        yesno = input('Do these values look acceptable? (Y/y/N/n)')

    if yesno in ['Y','y']:
        data = np.genfromtxt(args.volt_file,names=['uid','modid','chanid','voltage','current','ramp'],dtype=None,encoding='utf-8')
        datadict = {}
        for item in data:
            datadict[item[0]] = {'modid':int(item[1]),'chanid':int(item[2]),'voltage':float(item[3]),'current':float(item[4]),'ramp':float(item[5])}

        Deltas = dict()
        Proj = dict()
        for idx,delta in deltas.items():
            Deltas[idx-center_indices[0]] = delta
            Proj[idx-center_indices[0]] = f"{args.data}_proj_x{idx}"

        for k,v in Deltas.items():
            curruid = his_uid_map[k]
            currval = datadict[curruid]
            currpmt = reverse_pmt_uid_map[curruid]
            currvolt = currval['voltage']
            if( abs(v) > 0.5 ):
                newvolt = currvolt+v
                if( v < 0 ):
                    print(f'{Proj[k]} : {currpmt}: {currvolt}{v} -> {newvolt}')
                else:
                    print(f'{Proj[k]} : {currpmt}: {currvolt}+{v} -> {newvolt}')
                datadict[curruid]['voltage'] = newvolt
            else:
                print(f'{Proj[k]} : {currpmt} does not need to change')
        
        with open(args.output,'w') as ouf:
            ouf.write("## MPOD id , Module Number , Channel Number , Set Voltage , Set Current Limit , Set Ramp Rate (per module)\n")
            for k,d in datadict.items():
                ouf.write(f"{k} {d['modid']} {d['chanid']} {d['voltage']:.6f} {d['current']} {d['ramp']}\n")
    else:
        print('Not outputting anything, have a nice day :)')


