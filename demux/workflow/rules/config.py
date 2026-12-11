import re
from pathlib import Path
import pandas as pd
from collections import defaultdict


#############################
### Parse Run Info/Params ###
#############################
from interop import py_interop_run
import xml.etree.ElementTree as ET

run_info = py_interop_run.info()
run_info.read(config["bcl"])
# Flowcell Side
flowcell_side = (
    ET.parse(Path(config["bcl"]) / "RunParameters.xml").getroot().find("Side")
)
if flowcell_side is not None:
    flowcell_side = flowcell_side.text


####################
### Check config ###
####################

config["bcl"] = Path(config["bcl"])
config["sample_sheet"] = Path(config["sample_sheet"])
config["out_dir"] = Path(config["out_dir"])

# Lanes
if config.get("lanes"):
    ss_lanes = set(str(config["lanes"]).split(","))
else:
    ss_lanes = set(map(str, range(1, run_info.flowcell().lane_count() + 1)))

# Idx file
config["idx_list"] = Path(config["idx_list"])
if not config["idx_list"].is_absolute():
    config["idx_list"] = (Path(workflow.basedir) / ".." / config["idx_list"]).resolve()

# Metadata
ss_id = re.match(
    r"(?P<date>\d{6})_samplesheet_(?P<flowcell_type>\w+?)(?P<flowcell_side>[AB])?[_.]",
    config["sample_sheet"].name,
).groupdict()
run_id = re.search(
    r"(?P<date>\d{6})_(?P<instrument>[A-Z]{1,2}\d{5})_(?P<run_n>\d+)_(?P<flowcell_side>[AB])?(?P<flowcell_id>\w{9})",
    config["bcl"].name,
).groupdict()
assert ss_id["date"] == run_id["date"], (
    f"""Date in BCL folder and SampleSheet does not match: {ss_id["date"]} != {run_id["date"]}"""
)
assert ss_id["flowcell_side"] == run_id["flowcell_side"], (
    f"""Flowcell side in BCL folder and SampleSheet does not match: {ss_id["flowcell_side"]} != {run_id["flowcell_side"]}"""
)
assert run_info.name() == config["bcl"].name, (
    f"""Run ID in BCL folder and run info does not match: {run_info.name()} != {config["bcl"].name}"""
)
assert run_info.instrument_name() == run_id["instrument"], (
    f"""Instrument in BCL folder and run info does not match: {run_info.instrument_name()} != {run_id["instrument"]}"""
)
assert run_info.run_number() == int(run_id["run_n"]), (
    f"""Run number in BCL folder and run info does not match: {run_info.run_number()} != {int(run_id["run_n"])}"""
)
assert run_info.flowcell_id() == run_id["flowcell_id"], (
    f"""Flowcell ID in BCL folder and run info does not match: {run_info.flowcell_id()} != {run_id["flowcell_id"]}"""
)
assert flowcell_side == run_id["flowcell_side"], (
    f"""Flowcel side in BCL folder and run info does not match: {flowcell_side} != {run_id["flowcell_side"]}"""
)


###################
### SampleSheet ###
###################
from samshee.samplesheetv2 import read_samplesheetv2

ss = read_samplesheetv2(config["sample_sheet"])
# Samples
ss_samples = pd.DataFrame.from_dict(ss.applications["BCLConvert"]["data"])
assert sum(ss_samples["Sample_ID"].isna()) == 0, "Some entries do not have a Sample_ID."
# Reads
ss_reads = ["1", "2"] if run_info.is_paired_end() else ["1"]
# Assign lane number to samples
if "Lane" in ss_samples.columns:
    ss_lanes = set(map(str, ss_samples["Lane"].unique())).intersection(ss_lanes)
else:
    ss_samples = ss_samples.assign(Lane=[ss_lanes] * ss_samples.shape[0]).explode(
        "Lane"
    )
ss_samples = ss_samples.astype({"Lane": "string"})
# Assign sample numbers
ss_samples["sample_n"] = pd.factorize(ss_samples["Sample_ID"])[0] + 1
assert (
    ss_samples.drop(columns="Lane")
    .groupby(["Sample_ID"])
    .nunique()["sample_n"]
    .eq(1)
    .all()
), "Sample_ID have different Sample_N. Check your Samplesheet."
# Assign R1/R2
ss_samples = ss_samples.assign(read=[ss_reads] * ss_samples.shape[0]).explode("read")
# Restrict to relevant lanes
ss_samples = ss_samples[ss_samples["Lane"].isin(ss_lanes)]
assert not ss_samples.empty, "No samples to process"
# Projects
ss_proj = ss_samples["Sample_Project"].unique().tolist()
# Pools
ss_pools = defaultdict(list)
[
    ss_pools[val].append(tag.removeprefix("PoolLane"))
    for tag, val in ss.header.items()
    if tag.startswith("PoolLane") and tag.removeprefix("PoolLane") in ss_lanes
]
# Assertions
assert run_info.is_paired_end() == ("Read2Cycles" in ss.reads.keys()), (
    "Paired-end status in run info and SampleSheet does not match"
)


##################
### Index List ###
##################
# Check if indexes are in SS
idx_list = pd.read_table(config["idx_list"])
# Add index suffix
idx_len_max = idx_list["p7seq"].str.len().max()
idx_list["p7seq"] = idx_list.apply(
    lambda row: (row.p7seq + config["adapter_seqs"]["p7"])[:idx_len_max], axis=1
)
idx_list["p5seq"] = idx_list.apply(
    lambda row: (row.p5seq + config["adapter_seqs"]["p5"])[:idx_len_max], axis=1
)
# Add p5 in reverse complement
idx_list["p5seq_RC"] = (
    idx_list["p5seq"].str.translate(str.maketrans("ATCGatcg", "TAGCtagc")).str[::-1]
)
adapt_valid = ss_samples["Index"].isin(idx_list["p7seq"]) == ss_samples["Index2"].isin(
    idx_list["p5seq_RC"]
)
assert all(adapt_valid), (
    f"""unexpected index pairs in SampleSheet. Maybe i7 or i5 are in reverse-complement?\n{ss_samples[~adapt_valid].drop(["Lane", "read"], axis="columns").drop_duplicates()}"""
)


### Run ID - add 20 year prefix, if not present
run_id = config["bcl"].name
if not run_id.startswith("20"):
    run_id = f"20{run_id}"


##############
### Output ###
##############
if config["out_dir"].resolve() == Path("/maps/datasets/caeg_fastq"):
    config["out_dir"] = config["out_dir"] / run_id[0:4]
    caeg_data = True
else:
    caeg_data = False
# Check if folder exists
assert not (config["out_dir"] / run_id).exists() or config.get("resume", False), (
    f"Output folder {config['out_dir'] / run_id} already exists! Please rename/delete folder and retry."
)


# Paths
fastq_sample = "<out_dir>/{run_id}/{Sample_Project}/{Sample_ID}_S{sample_n}_L00{Lane}_R{read}_001.fastq.gz"
fastq_undetermined = "<out_dir>/{run_id}/Undetermined_S0_L00{Lane}_R{read}_001.fastq.gz"


# Print info
print(f"""{header}
BCL folder: {config["bcl"]}
SampleSheet: {config["sample_sheet"]}
Output folder: {config["out_dir"]}
Index list: {config["idx_list"]}
Run: {run_info.name()}
Instrument: {run_info.instrument_name()}
Run Number: {run_info.run_number()}
Flowcell Side: {flowcell_side}
Flowcell: {run_info.flowcell_id()}
Lanes in Flowcell: {run_info.flowcell().lane_count()}
Lane(s) to process: {sorted(ss_lanes)}
Project(s) to process: {sorted(set(ss_proj))}
Pool(s) to process: {sorted(set(ss_pools.keys()))}
Date: {run_info.date()}
Total Cycles: {run_info.total_cycles()}
Paired-End: {run_info.is_paired_end()}
CAEG data: {caeg_data}""")


##################
### User Input ###
##################
in_analyses = config["bcl"] / "Analysis"
if in_analyses.exists():
    # Choose analysis, by default is the last
    in_analysis = sorted(in_analyses.glob("[0-9]/Data"))[
        config.get("analysis_n", 0) - 1
    ]

    assert config["bcl"] / "CopyComplete.txt", "File CopyComplete.txt is not present!"
    assert in_analysis / "Secondary_Analysis_Complete.txt", (
        "File Secondary_Analysis_Complete.txt is not present!"
    )

    print(
        f"""Found analysis data in '{in_analysis}'.\nDo you want to demultiplex this data again? [y/n/q]: """,
        end="",
        file=sys.stderr,
    )
    if not config.get("demux"):
        from builtins import input as user_input

        config["demux"] = user_input()

    match config["demux"]:
        case "y" | "Y" | "yes" | "Yes" | "YES":
            print("Re-demultiplexing data...", file=sys.stderr)
            config["demux"] = True
        case "n" | "N" | "no" | "No" | "NO":
            print("Using existing data...", file=sys.stderr)
            config["demux"] = False
        case "q" | "Q" | "quit" | "Quit" | "QUIT":
            print("Quitting...", file=sys.stderr)
            exit(0)
        case _:
            print("Unknown command!", file=sys.stderr)
            exit(1)
else:
    print(
        f"""Demultiplexing locally (could not find '{config["bcl"] / "Analysis"}' folder).""",
        file=sys.stderr,
    )
    config["demux"] = True

assert not (config.get("lanes") and config["demux"]), (
    "Re-demultiplexing a subset of the lanes is currently not supported."
)


sampleID_regex = r"LV\d{10}-(LV\d{10}-)?(LV\d{10}|(Lib|Exr)[PN]TC\d{8})-(LV\d{10}|CGG[23]\d{6}|(Smpl|Lib|Exr)NTC|proxy\d{11})"
if caeg_data:
    # Validate samples names
    r = re.compile(sampleID_regex)
    sampleID_match = ss_samples["Sample_ID"].apply(lambda x: bool(r.match(x)))
    assert sampleID_match.all(), f"Invalid Sample IDs found:\n{ss_samples[~sampleID_match]}"
