from pathlib import Path
import argparse
import subprocess
import ROOT
import json
from tools import ALL_BINS


split_bins = {"Pho" : [], "SV" : [], "Mixed" : []}
def ParseObjectBins(dirname):
    files = Path(dirname).glob("*.txt")
    cardname = [file.name for file in files][0]
    with open(dirname+"/"+cardname,"r") as f:
        for line in f:
            if "shapes * " not in line:
                continue
            binname = line.split(" ")[2]
            if "Pho" in binname and "SV" not in binname:
                split_bins["Pho"].append(binname)
            elif "Pho" in binname and "SV" in binname:
                split_bins["Mixed"].append(binname)
            else:
                split_bins["SV"].append(binname)





argparser = argparse.ArgumentParser()
argparser.add_argument("-d","--directory",help="datacard directory",required=True)
argparser.add_argument("-s","--signal",help="which signal to run over",choices=["gogoGZ","gogoHH","gogoQQ","sqsqG"],default="gogoGZ")
argparser.add_argument("--mS",help="run over only this parent sparticle mass",default=None)
argparser.add_argument("--mN2",help="run over only this N2 sparticle mass",default=None)
argparser.add_argument("--mN1",help="run over only this N1 sparticle mass",default=None)
argparser.add_argument("--ctau",help="run over only this ctau",default=None)
argparser.add_argument("-e","--extra",help="extra output file label",default=None)
argparser.add_argument("--mask",help='mask channels',choices=['Pho','SV','Mixed'],default=None)
#explicit mask (llpcombine.py): the bins to mask are given, not guessed from their names
argparser.add_argument("--mask-tag",help="label of an explicit mask, used in the file names like --mask (with --mask-params)",default=None)
argparser.add_argument("--mask-params",help="explicit mask: mask_<bin>=1,... for --setParameters (with --mask-tag)",default=None)
args = argparser.parse_args()
if (args.mask_tag is None) != (args.mask_params is None):
    argparser.error("give both --mask-tag and --mask-params")
if args.mask is not None and args.mask_tag is not None:
    argparser.error("--mask and --mask-tag/--mask-params are exclusive")
if args.mask_tag is not None:
    args.mask = args.mask_tag

cmd = "combineTool.py -M AsymptoticLimits --there --parallel 4"
dirs = Path(args.directory).iterdir()

#run asymptotic limits
for idx, d in enumerate(dirs):
    dname = d.name+"/"
    if args.signal not in dname:
        continue
    if args.mS is not None and "_"+args.mS+"_" not in dname:
        continue
    if args.mN2 is not None and "_"+args.mN2+"_" not in dname:
        continue
    if args.mN1 is not None and "_"+args.mN1+"_" not in dname:
        continue
    if args.ctau is not None and f"_{args.ctau}"+"/" not in dname:
        continue
    mass = d.name[d.name.find("_")+1:]
    if args.mask is None:
        oname = f"{args.directory}{d.name}/higgsCombine_{mass}.AsymptoticLimits.mH120.root"
    else:
        oname = f"{args.directory}{d.name}/higgsCombine_{mass}_mask{args.mask}.AsymptoticLimits.mH120.root"
    if Path(oname).exists():
        print(f"Skipping {args.directory}{d.name}. AsymptoticLimits file already exists.")
        continue
    print("Running limits for",d.name)
    if args.mask is not None:
        print("Masking",args.mask,"channels")
        #puts the workspace in the same directory as the datacard
        ws_cmd = f"combineTool.py -M T2W -i {args.directory}{d.name}/*.txt -o ws_with_masks.root --channel-masks"
        if not Path(f"{args.directory}{d.name}/ws_with_masks.root").exists():
            print("Making workspace with mask parameters")
            subprocess.run(ws_cmd.split(" "))
        else:
            print(f"Skipping workspace for {args.directory}{d.name}. Already exists.")
        if args.mask_params is not None:
            mask_params = args.mask_params
        else:
            #get binnames from datacard
            ParseObjectBins(f"{args.directory}{d.name}")
            mask_chs = split_bins[args.mask]
            mask_params = ""
            for ch in mask_chs:
                mask_params += f"mask_{ch}=1,"
            mask_params = mask_params[:-1]
        d_cmd = f"{cmd} -n _{mass}_mask{args.mask} -d {args.directory}{d.name}/ws_with_masks.root --setParameters {mask_params}"
    else:
        d_cmd = f"{cmd} -n _{mass} -d {args.directory}{d.name}/*.txt"
    subprocess.run(d_cmd.split(" "))

#reset iterator
dirs = Path(args.directory).iterdir()
#collect limits in json
js_out = {}
dirname = args.directory[args.directory.find("datacards_")+10:].strip("/")
if not Path("limits").is_dir():
    Path("limits").mkdir(parents=True,exist_ok=True)
outname = "limits/"+dirname+"_"+args.signal+"_limits"
if args.mS is not None:
    outname += f"_mGl-{args.mS}"
if args.mN2 is not None:
    outname += f"_mN2-{args.mN2}"
if args.mN1 is not None:
    outname += f"_mN1-{args.mN1}"
if args.ctau is not None:
    outname += f"_ctau-{args.ctau}"
if args.mask is not None:
    outname += f"_mask{args.mask}"
for idx, d in enumerate(dirs):
    dname = d.name+"/"
    if args.signal not in dname:
        continue
    if args.mS is not None and "_"+args.mS+"_" not in dname:
        continue
    if args.mN2 is not None and "_"+args.mN2+"_" not in dname:
        continue
    if args.mN1 is not None and "_"+args.mN1+"_" not in dname:
        continue
    if args.ctau is not None and f"_{args.ctau}"+"/" not in dname:
        continue
    #assume only 1 asymptotic limit file in each directory
    print("Collecting limits for",d.name)
    mass = dname[dname.find(args.signal)+len(args.signal)+1:-1]
    if args.mask is not None:
        #exact tag: *maskPho* would also pick up a maskPhoMixed file in the same directory
        limits_name = f"*_mask{args.mask}.AsymptoticLimits.mH120.root"
    else:
        limits_name = f"*{mass}.AsymptoticLimits.mH120.root"
    asymlimits = [item for item in Path(args.directory+"/"+d.name).glob(limits_name)]
    n_asymlimits = len(asymlimits)
    if(n_asymlimits == 0):
        continue
    if(n_asymlimits > 1):
        print(f"Warning: there are {n_asymlimits} limits root files found in this directory. Will only use the first one found.")
    #get json key from datacard directory
    json_key = d.name[d.name.find("_")+1:]
    file_name = args.directory+"/"+d.name+"/"+asymlimits[0].name
    limit_file = ROOT.TFile(file_name)
    if limit_file.IsZombie() or limit_file.GetNkeys() == 0:
        print(f"Warning: skipping bad/empty file {file_name}")
        limit_file.Close()
        continue
    tree = limit_file.Get("limit")
    if not tree or not isinstance(tree, ROOT.TTree):
        print(f"Warning: no 'limit' TTree found in {file_name}, skipping")
        limit_file.Close()
        continue
    #from HiggsAnalysis code - toys and limit_err options not implemented
    for evt in tree:
        mh = json_key#str(evt.mh)
        if mh not in js_out:
            js_out[json_key] = {}
        if evt.quantileExpected == -1:
            js_out[mh]["obs"] = evt.limit
        elif abs(evt.quantileExpected - 0.5) < 1e-4:
            js_out[mh]["exp0"] = evt.limit
        elif abs(evt.quantileExpected - 0.025) < 1e-4:
            js_out[mh]["exp-2"] = evt.limit
        elif abs(evt.quantileExpected - 0.160) < 1e-4:
            js_out[mh]["exp-1"] = evt.limit
        elif abs(evt.quantileExpected - 0.840) < 1e-4:
            js_out[mh]["exp+1"] = evt.limit
        elif abs(evt.quantileExpected - 0.975) < 1e-4:
            js_out[mh]["exp+2"] = evt.limit
# print js_out
jsondata = json.dumps(js_out, sort_keys=True, indent=2, separators=(",", ": "))
# print jsondata
if args.extra is not None:
    outname += f"_{args.extra}"
outname += ".json"
with open(outname, "w") as out_file:
    out_file.write(jsondata)
print("Wrote limits to",outname)
