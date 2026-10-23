"""dep1023 (Tier-A batch 1 from the systematic review; Bruno 2026-10-22 13:36 CEST 'push everything to nemar private ASAP'):
Zenodo releases -> PRIVATE, never-published BIDS-iEEG trees.

  dubarry : Zenodo 4767854 (v 4767855), Dubarry et al. MIA companion dataset, CC-BY-4.0. PT_xx_signal_LFP.mat:
            F = float32 [channels x 3000 x trials] (picture-naming epochs, -1 .. 1.999 s around picture onset, 1 kHz),
            labels, Time, Favg (trial average), df. Epoched only -> DERIVATIVE: trials concatenated per patient in release
            order into one BrainVision float32 run (bit-exact), events per epoch + picture onset + response time.
Usage: python dep1023_conv.py <mode> <out_tree>
Prints CONVERT_DONE when every run reads back bit-identical to the release arrays.
"""
import glob, hashlib, json, os, re, shutil, sys

import numpy as np
import scipy.io as sio

R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005"
W23 = f"{R}/work/dep1023"
sys.path.insert(0, f"{R}/harness")
from b3w3_common import wjson, wtsv, write_vhdr, scrub_mat_header  # noqa: E402
import mne  # noqa: E402

mne.set_log_level("ERROR")
MODE, OUT = sys.argv[1], sys.argv[2]
COLS = ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"]
PRIV = ("Private NEMAR copy of Zenodo record {rec}; do not publish. The record is openly released under the licence quoted "
        "below; this copy was deposited as a PRIVATE, never-published NEMAR dataset by decision of Bruno Aristimunha "
        "(October 2026: \"push everything to nemar private\"). Publication, release or any change of visibility is not "
        "authorised for this copy.")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def copy_scrubbed_mat(src, dst):
    """Copy a MAT file to sourcedata with only the 116-byte text header creation day set to 01. Returns True if data bytes identical."""
    b = open(src, "rb").read()
    nb, _ = scrub_mat_header(b)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(dst, "wb") as o:
        o.write(nb)
    return len(nb) == len(b) and nb[116:] == b[116:]


def mne_check(raw, n_times, nch, seg, ref):
    """MNE reads the run with the right shape and the values equal the reference up to MNE's unit scale (units n/a -> scale 1 or 1e-6)."""
    if raw.n_times != n_times or len(raw.ch_names) != nch:
        return False
    ref = ref.astype(np.float64)
    for k in (1.0, 1e-6):
        if np.allclose(seg, ref * k, rtol=1e-6, atol=0, equal_nan=True):
            return True
    return False


def group_of(label):
    m = re.match(r"^([A-Za-z]+'?)", label)
    return m.group(1) if m else "n/a"


# ------------------------------------------------------------------------------------------------ dubarry
def dubarry():
    import pandas as pd
    S = f"{W23}/zen-4767854/sourcedata_zenodo"
    loc = pd.read_excel(f"{S}/loc_table_MIA.xlsx")
    rts = pd.read_excel(f"{S}/DENOVIS_Rts_MIA.xlsx")
    recs, subs = [], []
    for f in sorted(glob.glob(f"{S}/PT_*_signal_LFP.mat")):
        pt = re.match(r"^(PT_\d+)_signal_LFP\.mat$", os.path.basename(f)).group(1)
        sub = "sub-" + pt.replace("_", ""); subs.append((sub, pt))
        D = os.path.join(OUT, sub, "ieeg"); os.makedirs(D, exist_ok=True)
        d = sio.loadmat(f)
        F = d["F"]; assert F.dtype == np.float32 and F.ndim == 3, (f, F.dtype, F.shape)
        t = d["Time"].ravel().astype(np.float64)
        labels = [str(np.asarray(c).ravel()[0]) for c in d["labels"].ravel()]
        nch, ns, ntr = F.shape
        assert len(labels) == nch and len(t) == ns
        dt = np.diff(t); fs = float(round(1.0 / float(np.median(dt)), 6))
        assert np.allclose(dt, 1 / fs, atol=1e-9), f
        z = int(np.argmin(np.abs(t))); assert abs(t[z]) < 0.5 / fs
        df = int(np.asarray(d["df"]).ravel()[0]) if "df" in d else None
        # Favg check: is it the trial mean of F?
        favg_eq = None
        if "Favg" in d:
            favg_eq = float(np.nanmax(np.abs(d["Favg"].astype(np.float64) - F.astype(np.float64).mean(axis=2))))
        stem = f"{sub}_task-naming_ieeg"
        X = np.ascontiguousarray(np.transpose(F, (2, 1, 0)).reshape(ntr * ns, nch))  # trial-major, time, channel (multiplexed)
        X.astype("<f4").tofile(os.path.join(D, stem + ".eeg"))
        write_vhdr(os.path.join(D, stem), nch, fs, labels, ["n/a"] * nch,
                   comment=f"dep1023_conv.py: Zenodo 4767855 {os.path.basename(f)} F (channels x time x trials) concatenated in trial order, float32 bit-exact")
        back = np.fromfile(os.path.join(D, stem + ".eeg"), dtype="<f4").reshape(ntr, ns, nch)
        rt = bool(np.array_equal(np.transpose(back, (2, 1, 0)), F, equal_nan=True))
        raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
        seg = raw.get_data(start=ns, stop=2 * ns) if ntr > 1 else raw.get_data(start=0, stop=ns)
        mne_ok = mne_check(raw, ntr * ns, nch, seg, F[:, :, 1 if ntr > 1 else 0])
        # response times: rows of this patient, indata==1 in order -> epochs in release order
        rp = rts[rts["Patient"] == pt].sort_values("order")
        kept = rp[rp["indata"] == 1]
        rt_map = list(kept["RT"]) if len(kept) == ntr else None
        orders = list(kept["order"]) if len(kept) == ntr else None
        ev = []
        for i in range(ntr):
            p0 = i * ns
            ev.append([round(p0 / fs, 6), round(ns / fs, 6), "epoch", i + 1, orders[i] if orders else "n/a", "n/a", p0])
            ev.append([round((p0 + z) / fs, 6), 0.0, "picture_onset", i + 1, orders[i] if orders else "n/a",
                       (rt_map[i] / 1000.0) if rt_map else "n/a", p0 + z])
            if rt_map and np.isfinite(rt_map[i]) and rt_map[i] > 0 and z + rt_map[i] / 1000.0 * fs < ns:
                ev.append([round((p0 + z) / fs + rt_map[i] / 1000.0, 6), 0.0, "vocal_response_onset", i + 1, orders[i], rt_map[i] / 1000.0,
                           p0 + z + int(round(rt_map[i] / 1000.0 * fs))])
        wtsv(os.path.join(D, f"{sub}_task-naming_events.tsv"), ["onset", "duration", "trial_type", "epoch", "trial_order", "response_time", "sample"], ev)
        lp = loc[loc["Patient"] == pt]
        lmap = {str(r.Electrode): (str(r.Lateralization), str(r.Region)) for r in lp.itertuples()}
        rows = []
        for n in labels:
            lat, reg = lmap.get(n, ("n/a", "n/a"))
            rows.append([n, "SEEG", "n/a", "n/a", "n/a", fs, "n/a", group_of(n), "good", "n/a",
                         f"intracerebral contact (release label); loc_table_MIA.xlsx: side {lat}, region {reg}" if n in lmap else "intracerebral contact (release label); not in loc_table_MIA.xlsx"])
        wtsv(os.path.join(D, f"{sub}_task-naming_channels.tsv"), COLS, rows)
        wtsv(os.path.join(D, f"{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group", "hemisphere", "region_release"],
             [[n, "n/a", "n/a", "n/a", "n/a", group_of(n), {"R": "R", "L": "L"}.get(lmap.get(n, ("n/a",))[0], "n/a"), lmap.get(n, ("", "n/a"))[1]] for n in labels])
        wjson(os.path.join(D, f"{sub}_space-Other_electrodes.json"), {
            "SpatialReference": "none: the release has no electrode coordinates",
            "hemisphere": {"Description": "Lateralization column of loc_table_MIA.xlsx (R/L)"},
            "region_release": {"Description": "Region column of loc_table_MIA.xlsx, verbatim (authors' anatomical abbreviation; 'blanc' = French for white matter as used by the authors)"}})
        wjson(os.path.join(D, f"{sub}_space-Other_coordsystem.json"), {
            "iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
            "iEEGCoordinateSystemDescription": "No contact coordinates in the release; only the authors' side and region labels (loc_table_MIA.xlsx). x, y, z = n/a."})
        wjson(os.path.join(D, stem + ".json"), {
            "TaskName": "naming",
            "TaskDescription": "Picture naming (Dubarry et al. 2017, Psychological Science): pictures named aloud; release epochs of 3 s, -1 s to +2 s around picture onset",
            "SamplingFrequency": fs, "PowerLineFrequency": 50, "SoftwareFilters": "n/a",
            "iEEGReference": "not stated in the release", "iEEGGround": "n/a",
            "iEEGPlacementScheme": "intracerebral depth electrodes (SEEG) implanted for clinical epilepsy evaluation (Dubarry et al. 2017)",
            "SEEGChannelCount": nch, "ECOGChannelCount": 0,
            "RecordingType": "epoched", "EpochLength": round(ns / fs, 6), "RecordingDuration": round(ntr * ns / fs, 6)})
        recs.append(dict(src=os.path.basename(f), md5=md5(f), stem=stem, nch=nch, n_trials=ntr, samples_per_trial=ns, fs=fs,
                         dur_s=ntr * ns / fs, df=df, favg_max_abs_diff_vs_trial_mean=favg_eq, rt_rows_kept=len(kept),
                         rt_matched=rt_map is not None, labels_in_loc_table=sum(n in lmap for n in labels), roundtrip_f32=rt, mne_ok=mne_ok))
        print(stem, nch, ntr, "rt", rt, "mne", mne_ok, "rts", len(kept), "favg", favg_eq, flush=True)
    SD = os.path.join(OUT, "sourcedata", "zenodo-4767855"); src_ok = True
    for f in sorted(glob.glob(f"{S}/*.mat")):
        src_ok &= copy_scrubbed_mat(f, os.path.join(SD, os.path.basename(f)))
    for x in ("loc_table_MIA.xlsx", "DENOVIS_Rts_MIA.xlsx"):
        df_ = pd.read_excel(f"{S}/{x}")
        df_.to_csv(os.path.join(SD, x.replace(".xlsx", ".tsv")), sep="\t", index=False, na_rep="n/a")
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "release_id", "n_epochs", "n_channels"],
         [[s, p, r["n_trials"], r["nch"]] for (s, p), r in zip(subs, recs)])
    wjson(os.path.join(OUT, "participants.json"), {"release_id": {"Description": "Patient code in the release file names (PT_xx)"},
                                                   "n_epochs": {"Description": "number of picture-naming epochs in the release file"},
                                                   "n_channels": {"Description": "number of contacts in the release file"}})
    wjson(os.path.join(OUT, "task-naming_events.json"), {
        "trial_type": {"Levels": {"epoch": "one release epoch (3 s, -1 to +2 s around picture onset)", "picture_onset": "time zero of the epoch (release Time vector = 0)",
                                  "vocal_response_onset": "picture onset + response time from DENOVIS_Rts_MIA.xlsx (only when inside the epoch)"}},
        "epoch": {"Description": "1-based index of the epoch in the release array (third dimension of F)"},
        "trial_order": {"Description": "'order' column of DENOVIS_Rts_MIA.xlsx for this epoch (rows with indata = 1, in order); n/a when the counts do not match"},
        "response_time": {"Description": "naming response time from DENOVIS_Rts_MIA.xlsx (RT, ms in the release) converted to seconds", "Units": "s"},
        "sample": {"Description": "0-based sample in the concatenated run"}})
    hrs = sum(r["dur_s"] for r in recs) / 3600
    rec = "10.5281/zenodo.4767855 (concept 10.5281/zenodo.4767854)"
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "Picture-naming SEEG epochs, companion dataset to the MIA toolbox (Dubarry et al.) - private NEMAR copy, derivative",
        "BIDSVersion": "1.10.0", "DatasetType": "derivative", "License": "CC-BY-4.0",
        "Authors": ["A.-Sophie Dubarry", "Catherine Liégeois-Chauvel", "Agnès Trébuchon", "Christian Bénar", "F.-Xavier Alario"],
        "HowToAcknowledge": "Cite the Zenodo record doi:10.5281/zenodo.4767855 and Dubarry AS, Llorens A, Trébuchon A, Carron R, Liégeois-Chauvel C, Bénar CG, Alario FX. Estimating parallel processing in a language task using single-trial intracerebral electroencephalography. Psychol Sci 2017;28:414-426, doi:10.1177/0956797616681296.",
        "ReferencesAndLinks": ["https://doi.org/10.5281/zenodo.4767855", "https://doi.org/10.1177/0956797616681296", "https://github.com/annesodub/mia", "http://www.neurotrack.fr/mia/"],
        "SourceDatasets": [{"DOI": "doi:10.5281/zenodo.4767855", "URL": "https://zenodo.org/records/4767855"}],
        "GeneratedBy": [{"Name": "Authors' MIA database export", "Description": "Single-trial epochs (-1 to +2 s around picture onset) at 1000 Hz, as released (PT_xx_signal_LFP.mat)."},
                        {"Name": "dep1023_conv.py", "Description": "Epochs concatenated per patient into BrainVision float32 runs (bit-identical values); release files kept in sourcedata/. Code in code/."}]})
    open(os.path.join(OUT, "README"), "w").write(f"""# Picture-naming SEEG epochs (MIA companion dataset, Dubarry et al.) - PRIVATE NEMAR COPY, DERIVATIVE

{PRIV.format(rec=rec)}

## Source and licence
- Zenodo: "Companion dataset to an open-source toolbox for Multi-patient Intracerebral EEG Analysis (MIA)",
  A.-Sophie Dubarry, Catherine Liégeois-Chauvel, Agnès Trébuchon, Christian Bénar, F.-Xavier Alario (2021).
  doi:10.5281/zenodo.4767855 (concept record 10.5281/zenodo.4767854).
- Licence stated by the record: "Creative Commons Attribution 4.0 International" (CC-BY-4.0).
- Record description: "Human Intracranial data collected in a picture naming task as described in: Dubarry, A.S., Llorens,
  A., Trébuchon, A., Carron, R., Liégeois-Chauvel, C., Bénar, C.G., Alario, F.X., 2017. Estimating Parallel Processing in a
  Language Task Using Single-Trial Intracerebral Electroencephalography. Psychological Science 28, 414-426. This data was
  collected by Anais Llorens and organized as a MIA (open-source toolbox) database."

## Why this is a DERIVATIVE dataset
The release has only single-trial epochs (3 s each, -1 s to +2 s around picture onset, 1000 Hz) per patient, not continuous
recordings. Each patient's epochs are concatenated in release order into one run (`RecordingType` = epoched); the run is
therefore discontinuous at every epoch boundary (every 3000 samples).

## Contents
- {len(recs)} patients (`sub-PTxx` = release `PT_xx`), task `naming`, {sum(r['n_trials'] for r in recs)} epochs, {hrs:.3f} h of epoched signal.
- Values: float32, bit-identical to the release array `F` (channels x time x trials), checked for every run. The release gives
  no unit and no reference, so channels.tsv `units` and `reference` are `n/a` (the amplitudes are of the order of tens to
  hundreds, consistent with microvolts, but this is not stated).
- `events.tsv`: one `epoch` row per epoch, a `picture_onset` row at time zero, and `vocal_response_onset` at picture onset +
  response time when the response falls inside the epoch. Response times come from `DENOVIS_Rts_MIA.xlsx` (rows with
  `indata` = 1, in `order`, matched to the epochs only when their number equals the number of epochs; otherwise `n/a`).
- Electrodes: no coordinates in the release. `electrodes.tsv` (space-Other, x/y/z = n/a) carries the authors' side and
  region labels from `loc_table_MIA.xlsx` verbatim.
- `sourcedata/zenodo-4767855/`: all release MAT files (only the MAT text-header creation day set to 01; data bytes
  identical) and the two spreadsheets as TSV. The release field `Favg` (trial average) stays in the MAT files only.
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    return recs, [s for s, _ in subs], hrs, src_ok


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    fn = {"dubarry": dubarry}[MODE]
    recs, subs, hrs, src_ok = fn()
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    for f in (os.path.abspath(__file__), f"{R}/harness/b3w3_common.py"):
        shutil.copy(f, os.path.join(OUT, "code", os.path.basename(f)))
    json.dump(recs, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=0, default=str)
    ok = all(r["roundtrip_f32"] and r.get("mne_ok", True) for r in recs) and src_ok
    summ = dict(mode=MODE, runs=len(recs), subjects=subs, n_subjects=len(subs), hours=hrs, rt_all=ok, sourcedata_identical_after_header=src_ok)
    json.dump(summ, open(os.path.join(OUT, "code", "summary.json"), "w"), indent=1)
    print(json.dumps(summ))
    print("CONVERT_DONE" if ok else "CONVERT_RT_FAIL")
