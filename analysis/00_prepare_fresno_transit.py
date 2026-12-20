#!/usr/bin/env python3
"""Translate the FAX GTFS schedule into tract-level physical-access measures.

Snapshot source: Fresno Area Express GTFS, downloaded 2026-12-19 from
https://gis4u.fresno.gov/downloads/zip/fax_gtfs.zip. The feed's service window
is 2026-11-02 to 2027-01-10. We analyze Tuesday 2026-12-08, a normal weekday.
"""
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import geopandas as gpd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
GTFS = DATA / "fresno_gtfs" / "fax_gtfs.zip"
OUT = DATA / "fresno_transit"
OUT.mkdir(parents=True, exist_ok=True)
TRACTS = DATA / "fresno_city_tracts_2020" / "FresnoCity_censustracts2020.shp"
PLACES = DATA / "places2025_fresno.csv"

SERVICE_DATE = pd.Timestamp("2026-12-08")  # Tuesday, within feed service window


def read_csv_in_zip(name, **kwargs):
    with zipfile.ZipFile(GTFS) as z:
        return pd.read_csv(z.open(name), **kwargs)


def active_services(date):
    calendar = read_csv_in_zip("calendar.txt", dtype={"service_id": str})
    exceptions = read_csv_in_zip("calendar_dates.txt") if "calendar_dates.txt" in zipfile.ZipFile(GTFS).namelist() else pd.DataFrame()
    weekday = ["monday", "tuesday", "wednesday", "thursday", "friday", "saturday", "sunday"][date.weekday()]
    active = set(
        calendar.loc[
            (calendar[weekday].astype(int) == 1)
            & (calendar["start_date"].astype(int) <= int(date.strftime("%Y%m%d")))
            & (calendar["end_date"].astype(int) >= int(date.strftime("%Y%m%d"))),
            "service_id",
        ]
    )
    if not exceptions.empty:
        removed = exceptions.loc[
            (exceptions["date"].astype(int) == int(date.strftime("%Y%m%d")))
            & (exceptions["exception_type"].astype(int) == 2),
            "service_id",
        ]
        active -= set(removed)
        added = exceptions.loc[
            (exceptions["date"].astype(int) == int(date.strftime("%Y%m%d")))
            & (exceptions["exception_type"].astype(int) == 1),
            "service_id",
        ]
        active |= set(added)
    return active


def seconds(hhmmss):
    parts = str(hhmmss).split(":")
    if len(parts) < 3:
        return np.nan
    return int(parts[0]) * 3600 + int(parts[1]) * 60 + int(parts[2])


def stop_metrics():
    active = active_services(SERVICE_DATE)
    trips = read_csv_in_zip("trips.txt", dtype={"trip_id": str, "service_id": str, "route_id": str})
    active_trips = trips[trips["service_id"].isin(active)].copy()
    time = read_csv_in_zip("stop_times.txt", dtype={"trip_id": str, "stop_id": str})
    time = time[time["trip_id"].isin(set(active_trips["trip_id"]))].copy()
    time["departure_seconds"] = time["departure_time"].map(seconds)
    time = time[(time["departure_seconds"] >= 6 * 3600) & (time["departure_seconds"] <= 20 * 3600)]
    routes = active_trips[["trip_id", "route_id"]].drop_duplicates()
    time = time.merge(routes, on="trip_id", how="left")
    time = time[time["departure_seconds"].notna()]
    rows = []
    for stop, g in time.groupby("stop_id"):
        g = g.sort_values("departure_seconds")
        diffs = np.diff(g["departure_seconds"].values) / 60.0
        headway = float(np.median(diffs)) if len(diffs) else np.nan
        rows.append({
            "stop_id": str(stop),
            "weekday_departures": int(len(g)),
            "routes_at_stop": int(g["route_id"].nunique()),
            "median_headway_min": headway,
        })
    metrics = pd.DataFrame(rows)
    stops = read_csv_in_zip("stops.txt", dtype={"stop_id": str})
    stops = stops.merge(metrics, on="stop_id", how="left")
    stops["weekday_departures"] = stops["weekday_departures"].fillna(0).astype(int)
    stops["routes_at_stop"] = stops["routes_at_stop"].fillna(0).astype(int)
    return stops


def main():
    stops = stop_metrics()
    tracts = gpd.read_file(TRACTS)
    tract_crs = tracts.crs
    stops_geo = gpd.GeoDataFrame(
        stops.copy(),
        geometry=gpd.points_from_xy(stops["stop_lon"], stops["stop_lat"]),
        crs="EPSG:4326",
    ).to_crs(tract_crs)
    joined = gpd.sjoin(
        stops_geo[["stop_id", "stop_name", "weekday_departures", "routes_at_stop", "median_headway_min", "geometry"]],
        tracts[["GeoID", "ALand", "geometry"]],
        how="left", predicate="within",
    )
    inside = joined[joined["GeoID"].notna()].copy()
    outside = joined[joined["GeoID"].isna()]
    inside["area_km2"] = inside["ALand"] / 1e6
    inside["served_stop"] = inside["weekday_departures"] > 0
    rows = []
    for geoid, g in inside.groupby("GeoID"):
        served = g[g["served_stop"]]
        rows.append({
            "geoid_clean": str(geoid).zfill(11),
            "n_stops": int(len(g)),
            "served_stops": int(len(served)),
            "weekday_departures": int(g["weekday_departures"].sum()),
            "routes_served": int(g["routes_at_stop"].max()) if len(g) else 0,
            "median_stop_headway_min": float(served["median_headway_min"].median()) if len(served) and served["median_headway_min"].notna().any() else np.nan,
            "mean_stop_headway_min": float(served["median_headway_min"].mean()) if len(served) and served["median_headway_min"].notna().any() else np.nan,
            "area_km2": float(g["area_km2"].iloc[0]),
            "stops_per_km2": float(len(g) / g["area_km2"].iloc[0]),
        })
    transit = pd.DataFrame(rows)
    tracts_ids = tracts[["GeoID"]].copy()
    tracts_ids["geoid_clean"] = tracts_ids["GeoID"].astype(str).str.zfill(11)
    transit = tracts_ids[["geoid_clean"]].merge(transit, on="geoid_clean", how="left")
    for c in ["n_stops", "served_stops", "weekday_departures", "routes_served"]:
        transit[c] = transit[c].fillna(0).astype(int)

    places = pd.read_csv(PLACES, dtype={"tractfips": str})
    places["geoid_clean"] = places["tractfips"].str.zfill(11)
    transit = transit.merge(places[["geoid_clean", "totalpopulation"]], on="geoid_clean", how="left")
    transit["departures_per_1000_pop"] = (
        transit["weekday_departures"] / transit["totalpopulation"].replace(0, np.nan) * 1000
    )
    transit = transit.sort_values("geoid_clean")
    transit.to_csv(OUT / "fresno_city_transit.csv", index=False)
    print("GTFS stops:", len(stops), "Stops mapped inside Fresno city:", len(inside),
          "unmapped:", len(outside), "Fresno city tracts:", len(transit))
    print("Active weekday services:", active_services(SERVICE_DATE))
    print("Tracts with zero weekday departures:", int((transit.weekday_departures == 0).sum()))
    print(transit[["weekday_departures", "departures_per_1000_pop", "median_stop_headway_min", "served_stops"]].describe().round(2).to_string())


if __name__ == "__main__":
    main()
