"""Read-only exact comparison of task75 saved text/CSV evidence.

Print JSON; writing reports, copying files, and running solvers are separate.
Differences remain differences and return exit 1; no baseline is rewritten.
"""
import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path
import re
import tomllib

PATTERNS = {
    "theta_elements": r"周向单元数 n_theta: (\d+)",
    "thermal_elements": r"总单元数 ne: (\d+)",
    "thermal_nodes": r"总节点数 nT: (\d+)",
    "time_steps": r"总时间步数: (\d+)",
    "initial_voltage_v": r"初始电压: (\S+) V",
    "final_voltage_v": r"最终电压: (\S+) V",
    "voltage_drop_v": r"电压降: (\S+) V",
    "final_capacity_ah": r"最终容量: (\S+) Ah",
    "temperature_min_k": r"温度范围: (\S+) K ~ \S+ K",
    "temperature_max_k": r"温度范围: \S+ K ~ (\S+) K",
    "czm_d_max_percent": r"CZM 最终 D_max: (\S+)%",
    "czm_d_mean_percent": r"CZM 最终 D_mean: (\S+)%",
    "czm_max_effective_separation_m": r"CZM 最大有效分离位移: (\S+) m",
    "czm_fractured_elements": r"CZM 断裂单元数: (\d+)",
    "hoop_stress_min_mpa": r"最终环向应力范围: (\S+) ~ \S+ MPa",
    "hoop_stress_max_mpa": r"最终环向应力范围: \S+ ~ (\S+) MPa",
    "shear_stress_min_mpa": r"最终切向剪应力范围: (\S+) ~ \S+ MPa",
    "shear_stress_max_mpa": r"最终切向剪应力范围: \S+ ~ (\S+) MPa",
    "von_mises_max_mpa": r"全时域最大高斯点 von Mises 应力: (\S+) MPa",
    "equivalent_plastic_strain_max": r"全时域最大等效塑性应变: (\S+)",
}


def numeric(value):
    result = Decimal(value)
    if not result.is_finite():
        raise ValueError(f"nonfinite evidence: {value}")
    return result


def text_comparison(args):
    reference = tomllib.loads(args.reference.read_text(encoding="utf-8-sig"))["metrics"]
    log = args.candidate.read_text(encoding="utf-8-sig")
    candidate = {}
    for name, pattern in PATTERNS.items():
        matches = re.findall(pattern, log)
        if len(matches) != 1:
            raise ValueError(f"{name}: expected one metric, found {matches}")
        numeric(matches[0])
        candidate[name] = matches[0]
    candidate["exit_code"] = args.exit_code.read_text(encoding="utf-8-sig").strip()
    if set(reference) != set(candidate) or len(reference) != 21:
        raise ValueError("formal 21-item schema differs")
    checks = [dict(name=k, reference=reference[k], candidate=candidate[k],
                   passed=reference[k] == candidate[k]) for k in reference]
    return dict(reference=str(args.reference),candidate=str(args.candidate),
                passed=sum(c["passed"] for c in checks),total=21,refrozen=False,checks=checks)


def csv_comparison(args):
    def read(path):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader=csv.DictReader(stream)
            columns=reader.fieldnames
            rows=list(reader)
        if not columns or not rows or any(None in row or None in row.values() for row in rows):
            raise ValueError(f"incomplete CSV: {path}")
        return columns, rows
    columns, reference=read(args.reference)
    candidate_columns, candidate=read(args.candidate)
    if columns != candidate_columns or len(reference) != len(candidate):
        raise ValueError("CSV schema or row count differs")
    strings={"phase","termination_reason","interface","fractured"}
    checks=[]
    for column in columns:
        pairs=[(a[column],b[column]) for a,b in zip(reference,candidate)]
        changed=sum(a!=b if column in strings else numeric(a)!=numeric(b) for a,b in pairs)
        record=dict(column=column,changed_rows=changed,total_rows=len(pairs))
        if column not in strings:
            record["max_abs_difference"]=str(max(abs(numeric(a)-numeric(b)) for a,b in pairs))
        checks.append(record)
    return dict(reference=str(args.reference),candidate=str(args.candidate),
                total_rows=len(reference),passed=sum(c["changed_rows"]==0 for c in checks),
                total=len(checks),refrozen=False,checks=checks)


def toml_comparison(args):
    def read(path):
        with path.open("rb") as stream:
            record=tomllib.load(stream,parse_float=Decimal)
        # These identify the run/report, rather than its scientific results.
        ignored={k:record.pop(k) for k in ("source_head","run_directory","scope") if k in record}
        def flatten(value,prefix=""):
            if isinstance(value,dict):
                return {path:item for key,entry in value.items()
                        for path,item in flatten(entry,f"{prefix}/{key}").items()}
            if isinstance(value,(int,float,Decimal)) and not isinstance(value,bool):
                numeric(str(value))
            return {prefix:value}
        return flatten(record),ignored
    reference,reference_metadata=read(args.reference)
    candidate,candidate_metadata=read(args.candidate)
    if reference.keys()!=candidate.keys():
        raise ValueError(f"TOML scientific schema differs: {reference.keys() ^ candidate.keys()}")
    checks=[dict(name=k,reference=reference[k],candidate=candidate[k],passed=reference[k]==candidate[k])
            for k in sorted(reference)]
    return dict(reference=str(args.reference),candidate=str(args.candidate),
                reference_metadata=reference_metadata,candidate_metadata=candidate_metadata,
                passed=sum(c["passed"] for c in checks),total=len(checks),refrozen=False,checks=checks)


def config_comparison(args):
    def read(path):
        lines=path.read_text(encoding="utf-8-sig").splitlines()
        normalized=[]
        ignored=[]
        for index,line in enumerate(lines,1):
            if line.lstrip().startswith("debug_log_path:"):
                ignored.append(dict(line=index,kind="run_local_debug_path",value=line))
                normalized.append("debug_log_path: <run-local>")
            elif "function of type Main.JuBat.var" in line:
                ignored.append(dict(line=index,kind="compiler_closure_identity",value=line))
                normalized.append(re.sub(r"#\d+","#closure",line))
            else:
                normalized.append(line)
        return normalized,ignored
    reference,reference_metadata=read(args.reference)
    candidate,candidate_metadata=read(args.candidate)
    if len(reference)!=len(candidate):
        raise ValueError("configuration dump line count differs")
    checks=[dict(line=i,reference=a,candidate=b,passed=a==b)
            for i,(a,b) in enumerate(zip(reference,candidate),1)]
    return dict(reference=str(args.reference),candidate=str(args.candidate),
                reference_metadata=reference_metadata,candidate_metadata=candidate_metadata,
                passed=sum(c["passed"] for c in checks),total=len(checks),
                checks=[c for c in checks if not c["passed"]])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind",choices=("text","csv","toml","config"))
    parser.add_argument("--reference",required=True,type=Path)
    parser.add_argument("--candidate",required=True,type=Path)
    parser.add_argument("--exit-code",type=Path)
    args=parser.parse_args()
    if args.kind=="text" and args.exit_code is None:
        parser.error("text comparison requires --exit-code")
    result={"text":text_comparison,"csv":csv_comparison,"toml":toml_comparison,"config":config_comparison}[args.kind](args)
    print(json.dumps(result,ensure_ascii=False,indent=2,default=str))
    return 0 if result["passed"]==result["total"] else 1


if __name__=="__main__":
    raise SystemExit(main())
