#!/usr/bin/env python3
"""Prepare credential-free Central Valley extracts for the v3 expansion.

The script uses:
  * Local ACS DP03/S1701 extracts already present in the project data corpus.
  * ACS S2701 percent-uninsured extracts from the Census Data API (the key is
    read from a local file outside the repository and is never written into it).
  * ACS 2023 B01001/B03002/B15003 demographic tables from the Census Data API.
  * The statewide PLACES 2025 GIS-friendly tract file and CalEnviroScreen 5.0.

Derived files are written to data/central_valley/. The analysis script only
reads these credential-free derived extracts.
"""
from pathlib import Path
import json
import re
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "central_valley"
OUT.mkdir(parents=True, exist_ok=True)

SOURCE = Path("/home/grant/cchf-code/CaliforniaData")
PLACES_SOURCE = SOURCE / "PLACES__Census_Tract_Data_(GIS_Friendly_Format),_2025_release_20260402.csv"
DP03_TEMPLATE = str(SOURCE / "ACSDP5Y{year}.DP03-Data.csv")
S1701_TEMPLATE = str(SOURCE / "ACSST5Y{year}.S1701-Data.csv")
CES_SOURCE = DATA / "calenviroscreen50_070126.csv"

CV_COUNTIES = {
    "007": "Butte",
    "011": "Colusa",
    "019": "Fresno",
    "021": "Glenn",
    "029": "Kern",
    "031": "Kings",
    "035": "Lassen",
    "039": "Madera",
    "047": "Merced",
    "063": "Plumas",
    "067": "Sacramento",
    "077": "San Joaquin",
    "089": "Shasta",
    "091": "Sierra",
    "099": "Stanislaus",
    "101": "Sutter",
    "103": "Tehama",
    "107": "Tulare",
    "113": "Yolo",
    "115": "Yuba",
}
CV_FIPS = set(CV_COUNTIES)
COUNTY_LIST = ",".join(CV_COUNTIES)


def census_key():
    path = Path.home() / ".config" / "census_api.key"
    return path.read_text().strip()


def census_query(year, endpoint, get, counties=COUNTY_LIST):
    key = census_key()
    url = (
        f"https://api.census.gov/data/{year}/acs/{endpoint}"
        f"?get={urllib.parse.quote(get)}"
        f"&for=tract:*&in=state:06&in=county:{urllib.parse.quote(counties)}"
        f"&key={urllib.parse.quote(key)}"
    )
    with urllib.request.urlopen(url, timeout=180) as r:
        body = json.loads(r.read().decode())
    return pd.DataFrame(body[1:], columns=body[0])


def clean_numeric(df, cols):
    for c in cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        # Census API returns large negative sentinel codes (for example
        # -666666666 for a null estimate and -222222222 for a null MOE) when a
        # table cell is unavailable. ACS rates, margins, and commute minutes
        # cannot be negative, so treat these sentinel values as missing.
        df.loc[df[c] < -1_000_000, c] = np.nan
    return df


def parse_ci(s):
    nums = re.findall(r"[-+]?\d*\.?\d+", str(s))
    return (float(nums[0]), float(nums[1])) if len(nums) >= 2 else (np.nan, np.nan)


def prepare_places():
    df = pd.read_csv(PLACES_SOURCE, encoding="utf-8-sig", dtype=str)
    df.columns = [c.strip() for c in df.columns]
    df["county_fips"] = df["CountyFIPS"].astype(str)
    df["county_code"] = df["county_fips"].str[-3:]
    df = df[df["county_code"].isin(CV_FIPS)].copy()
    keep = {
        "TractFIPS": "geoid_clean",
        "CountyName": "county",
        "CountyFIPS": "county_fips",
        "TotalPopulation": "totalpopulation",
        "CHECKUP_CrudePrev": "checkup_crudeprev",
        "CHECKUP_Crude95CI": "checkup_crude95ci",
        "LPA_CrudePrev": "lpa_crudeprev",
        "LPA_Crude95CI": "lpa_crude95ci",
        "DENTAL_CrudePrev": "dental_crudeprev",
        "DENTAL_Crude95CI": "dental_crude95ci",
        "COLON_SCREEN_CrudePrev": "colon_screen_crudeprev",
        "COLON_SCREEN_Crude95CI": "colon_screen_crude95ci",
    }
    out = df[list(keep)].rename(columns=keep)
    out["geoid_clean"] = out["geoid_clean"].astype(str).str.zfill(11)
    out = clean_numeric(
        out,
        [
            "totalpopulation", "checkup_crudeprev", "lpa_crudeprev",
            "dental_crudeprev", "colon_screen_crudeprev",
        ],
    )
    for prefix, col in [("checkup", "checkup_crude95ci"), ("lpa", "lpa_crude95ci"),
                        ("dental", "dental_crude95ci"), ("colon_screen", "colon_screen_crude95ci")]:
        parsed = out[col].map(parse_ci)
        out[f"{prefix}_ci_low"] = parsed.map(lambda x: x[0])
        out[f"{prefix}_ci_high"] = parsed.map(lambda x: x[1])
        out[f"{prefix}_ci_width"] = out[f"{prefix}_ci_high"] - out[f"{prefix}_ci_low"]
    out["county_code"] = out["county_fips"].str[-3:]
    out["county_name"] = out["county"]
    return out


def prepare_ces():
    df = pd.read_csv(CES_SOURCE)
    df["county_name"] = df["county"].astype(str)
    df = df[df["county_name"].isin(set(CV_COUNTIES.values()))].copy()
    df["geoid_clean"] = df["tract"].astype(str).str.zfill(11)
    keep = [
        "geoid_clean", "county_name", "approx_loc", "ACS2024Pop",
        "asthma", "lbw", "cvd", "pm", "traffic", "diesel", "ozone",
        "pov", "edu", "unemp", "housingB", "PopChar", "CIscore",
    ]
    out = df[keep].copy()
    out = clean_numeric(out, [c for c in keep if c not in ("geoid_clean", "county_name", "approx_loc")])
    out["county_code"] = out["geoid_clean"].str[2:5]
    return out


def prepare_acs_wide():
    frames = []
    for year in range(2020, 2025):
        dp = pd.read_csv(
            DP03_TEMPLATE.format(year=year),
            usecols=["GEO_ID", "DP03_0025E", "DP03_0025M"],
            dtype=str, encoding="utf-8-sig", on_bad_lines="skip",
        )
        dp["geoid_clean"] = dp["GEO_ID"].astype(str).str[-11:]
        dp["county_code"] = dp["geoid_clean"].str[2:5]
        dp = dp[dp["county_code"].isin(CV_FIPS)].copy()
        dp = clean_numeric(dp, ["DP03_0025E", "DP03_0025M"])
        dp = dp.rename(columns={"DP03_0025E": "commute_time", "DP03_0025M": "commute_time_moe"})

        pov = pd.read_csv(
            S1701_TEMPLATE.format(year=year),
            usecols=["GEO_ID", "S1701_C03_001E", "S1701_C03_001M"],
            dtype=str, encoding="utf-8-sig", on_bad_lines="skip",
        )
        pov["geoid_clean"] = pov["GEO_ID"].astype(str).str[-11:]
        pov["county_code"] = pov["geoid_clean"].str[2:5]
        pov = pov[pov["county_code"].isin(CV_FIPS)].copy()
        pov = clean_numeric(pov, ["S1701_C03_001E", "S1701_C03_001M"])
        pov = pov.rename(columns={"S1701_C03_001E": "poverty_rate", "S1701_C03_001M": "poverty_rate_moe"})

        ins_cache = OUT / f"acs_s2701_{year}.csv"
        if ins_cache.exists():
            ins = pd.read_csv(ins_cache, dtype=str)
        else:
            ins = census_query(
                year, "acs5/subject", "S2701_C05_001E,S2701_C05_001M"
            )
            ins.to_csv(ins_cache, index=False)
        ins["geoid_clean"] = (
            ins["state"].astype(str) + ins["county"].astype(str) + ins["tract"].astype(str)
        )
        ins["county_code"] = ins["state"].astype(str) + ins["county"].astype(str)
        ins["county_code"] = ins["county_code"].str[-3:]
        ins = ins[ins["county_code"].isin(CV_FIPS)].copy()
        ins = clean_numeric(ins, ["S2701_C05_001E", "S2701_C05_001M"])
        ins = ins.rename(columns={
            "S2701_C05_001E": "uninsured_rate",
            "S2701_C05_001M": "uninsured_rate_moe",
        })

        merged = dp.merge(pov[["geoid_clean", "poverty_rate", "poverty_rate_moe"]], on="geoid_clean", how="outer")
        merged = merged.merge(ins[["geoid_clean", "uninsured_rate", "uninsured_rate_moe"]], on="geoid_clean", how="outer")
        merged["year"] = year
        merged["county_name"] = merged["geoid_clean"].str[2:5].map(CV_COUNTIES)
        merged = merged[
            ["year", "geoid_clean", "county_code", "county_name",
             "commute_time", "commute_time_moe", "poverty_rate", "poverty_rate_moe",
             "uninsured_rate", "uninsured_rate_moe"]
        ].sort_values(["county_code", "geoid_clean"])
        merged.to_csv(OUT / f"acs_wide_{year}.csv", index=False)
        frames.append(merged)
    return pd.concat(frames, ignore_index=True)


def prepare_demographics():
    b010 = census_query(2023, "acs5", "group(B01001)")
    b030 = census_query(2023, "acs5", "group(B03002)")
    b150 = census_query(2023, "acs5", "group(B15003)")
    for df in (b010, b030, b150):
        df["geoid_clean"] = df["state"].astype(str) + df["county"].astype(str) + df["tract"].astype(str)

    b010 = clean_numeric(b010, [c for c in b010.columns if c.endswith("E")])
    b030 = clean_numeric(b030, [c for c in b030.columns if c.endswith("E")])
    b150 = clean_numeric(b150, [c for c in b150.columns if c.endswith("E")])

    t = b010["B01001_001E"]
    female = sum(b010[f"B01001_{i:03d}E"] for i in range(27, 50))
    under18 = sum(b010[f"B01001_{i:03d}E"] for i in [3, 4, 5, 6, 27, 28, 29, 30])
    age18_24 = sum(b010[f"B01001_{i:03d}E"] for i in [7, 8, 9, 10, 31, 32, 33, 34])
    age25_44 = sum(b010[f"B01001_{i:03d}E"] for i in [11, 12, 13, 14, 35, 36, 37, 38])
    age45_64 = sum(b010[f"B01001_{i:03d}E"] for i in [15, 16, 17, 18, 19, 39, 40, 41, 42, 43])
    age65 = sum(b010[f"B01001_{i:03d}E"] for i in [20, 21, 22, 23, 24, 25, 44, 45, 46, 47, 48, 49])
    age = pd.DataFrame({
        "geoid_clean": b010["geoid_clean"], "pct_female": female / t * 100,
        "pct_under18": under18 / t * 100, "pct_age18_24": age18_24 / t * 100,
        "pct_age25_44": age25_44 / t * 100, "pct_age45_64": age45_64 / t * 100,
        "pct_age65plus": age65 / t * 100, "pop_age_sex": t,
    })
    rt = b030["B03002_001E"]
    w = b030["B03002_003E"]; bl = b030["B03002_004E"]; asn = b030["B03002_006E"]; his = b030["B03002_012E"]
    race = pd.DataFrame({
        "geoid_clean": b030["geoid_clean"], "pct_white_nh": w / rt * 100,
        "pct_black": bl / rt * 100, "pct_asian": asn / rt * 100,
        "pct_hispanic": his / rt * 100, "pct_other_race": (rt - w - bl - asn - his) / rt * 100,
        "pop_race": rt,
    })
    et = b150["B15003_001E"]
    less = sum(b150[f"B15003_{i:03d}E"] for i in range(2, 17))
    hs = b150["B15003_017E"] + b150["B15003_018E"]
    some = sum(b150[f"B15003_{i:03d}E"] for i in [19, 20, 21])
    bach = sum(b150[f"B15003_{i:03d}E"] for i in [22, 23, 24, 25])
    edu = pd.DataFrame({
        "geoid_clean": b150["geoid_clean"], "pct_less_hs": less / et * 100,
        "pct_hs_or_ged": hs / et * 100, "pct_some_college_or_assoc": some / et * 100,
        "pct_bachelor_plus": bach / et * 100, "pop_edu_25plus": et,
    })
    demo = age.merge(race, on="geoid_clean").merge(edu, on="geoid_clean")
    demo["county_code"] = demo["geoid_clean"].str[2:5]
    demo["county_name"] = demo["county_code"].map(CV_COUNTIES)
    demo = demo[demo["county_code"].isin(CV_FIPS)].copy()
    demo.to_csv(OUT / "acs_demographics_2023.csv", index=False)
    return demo


def prepare_county_poverty():
    key = census_key()
    url = (
        "https://api.census.gov/data/2023/acs/acs5/subject"
        "?get=NAME,S1701_C03_001E,S1701_C03_001M&for=county:*&in=state:06"
        f"&key={urllib.parse.quote(key)}"
    )
    with urllib.request.urlopen(url, timeout=180) as r:
        arr = json.loads(r.read().decode())
    df = pd.DataFrame(arr[1:], columns=arr[0])
    df["county_code"] = df["county"].astype(str)
    df = df[df["county_code"].isin(CV_FIPS)].copy()
    df["county_poverty_rate"] = pd.to_numeric(df["S1701_C03_001E"], errors="coerce")
    df["county_poverty_rate_moe"] = pd.to_numeric(df["S1701_C03_001M"], errors="coerce")
    df["county_name"] = df["county_code"].map(CV_COUNTIES)
    out = df[["county_code", "county_name", "county_poverty_rate", "county_poverty_rate_moe"]]
    out.to_csv(OUT / "county_poverty_2023.csv", index=False)
    return out


def validate_against_v2_city(wide, demo):
    city = pd.read_csv(DATA / "acs_demographics_2023.csv", dtype={"geoid_clean": str})
    city["geoid_clean"] = city["geoid_clean"].str.zfill(11)
    shared = city[["geoid_clean"]].merge(demo, on="geoid_clean", how="inner")
    diffs = []
    for c in ["pct_female", "pct_under18", "pct_age18_24", "pct_age25_44", "pct_age45_64",
              "pct_black", "pct_asian", "pct_hispanic", "pct_other_race",
              "pct_less_hs", "pct_hs_or_ged", "pct_some_college_or_assoc"]:
        left = city.set_index("geoid_clean")[c]
        right = demo.set_index("geoid_clean")[c]
        diffs.append(float((left.loc[shared.geoid_clean] - right.loc[shared.geoid_clean]).abs().max()))
    old_wide = pd.read_csv(DATA / "acs_wide_2024.csv", dtype={"geoid_clean": str})
    old_wide["geoid_clean"] = old_wide["geoid_clean"].str.zfill(11)
    new24 = wide[wide.year == 2024]
    cols = ["commute_time", "poverty_rate", "uninsured_rate"]
    wide_diffs = []
    left = old_wide.set_index("geoid_clean")
    right = new24.set_index("geoid_clean")
    shared_ids = left.index.intersection(right.index)
    for c in cols:
        wide_diffs.append(float((left.loc[shared_ids, c] - right.loc[shared_ids, c]).abs().max()))
    return len(shared_ids), max(diffs), max(wide_diffs)


def main():
    places = prepare_places()
    ces = prepare_ces()
    wide = prepare_acs_wide()
    demo = prepare_demographics()
    county_poverty = prepare_county_poverty()
    places.to_csv(OUT / "places2025_central_valley.csv", index=False)
    ces.to_csv(OUT / "ces5_central_valley.csv", index=False)
    shared_city, demo_diff, wide_diff = validate_against_v2_city(wide, demo)
    print("PLACES CV rows:", len(places))
    print("CES CV rows:", len(ces))
    print("ACS CV rows per year:", wide.groupby("year").size().to_dict())
    print("Demographics CV rows:", len(demo))
    print("County poverty rows:", len(county_poverty))
    print("City validation: n =", shared_city, "max demographic diff =", demo_diff,
          "max ACS-width diff =", wide_diff)
    common_pc = set(places.geoid_clean) & set(ces.geoid_clean)
    common_all = common_pc & set(wide[wide.year == 2024].geoid_clean) & set(demo.geoid_clean)
    print("PLACES∩CES:", len(common_pc), "PLACES∩CES∩ACS2024∩demo:", len(common_all))
    print("PLACES-only tracts:", sorted(set(places.geoid_clean) - set(ces.geoid_clean)))
    print("CES-only tracts:", sorted(set(ces.geoid_clean) - set(places.geoid_clean)))


if __name__ == "__main__":
    main()
