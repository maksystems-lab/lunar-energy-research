
from pathlib import Path

import numpy as np
import rasterio
import matplotlib.pyplot as plt

from pyproj import CRS, Transformer
from scipy import ndimage

BASE = Path(__file__).resolve().parent
OUT = BASE / "outputs"

OUT.mkdir(exist_ok=True)

sun_path = BASE / "data" / "AVGVISIB_85S_060M_201608.tiff"
psr_path = BASE / "data" / "LPSR_85S_060M_201608.tiff"


def read_raster(path):

    with rasterio.open(path) as src:

        raw = src.read(1, masked=True)

        scale = src.scales[0]
        offset = src.offsets[0]

        valid = ~np.ma.getmaskarray(raw)

        data = raw.data.astype(np.float64)
        data = data * scale + offset

        data[~valid] = np.nan

        print("\nFILE:", path.name)
        print("Shape:", data.shape)
        print("Data type:", src.dtypes[0])
        print("CRS:", src.crs)
        print("Resolution:", src.res)
        print("Bounds:", src.bounds)
        print("Transform:", src.transform)
        print("Scale:", scale)
        print("Offset:", offset)
        print("NoData:", src.nodata)

        print("Total pixels:", data.size)
        print("Valid pixels:", np.count_nonzero(valid))
        print("Missing pixels:", np.count_nonzero(~valid))

        print("Raw minimum:", raw.min())
        print("Raw maximum:", raw.max())
        print("Decoded minimum:", np.nanmin(data))
        print("Decoded maximum:", np.nanmax(data))

        return data, src.transform, src.crs, src.bounds


sun, transform, crs, bounds = read_raster(sun_path)

psr, psr_transform, psr_crs, psr_bounds = read_raster(psr_path)

print("\nPSR CLASS VALUES:")

classes, counts = np.unique(
    psr[np.isfinite(psr)],
    return_counts=True
)

for value, count in zip(classes, counts):
    print(value, count)

print("\nGRID ALIGNMENT:")

print("Same shape:", sun.shape == psr.shape)
print("Same CRS:", crs == psr_crs)
print("Same transform:", transform == psr_transform)

assert sun.shape == psr.shape
assert crs == psr_crs
assert transform == psr_transform

assert np.nanmin(sun) >= -1e-8
assert np.nanmax(sun) <= 1 + 1e-8

print("\nBasic validation passed.")



# STAGE 2: Geographical masking

R = 1737400

theta = np.deg2rad(5)

radius = 2 * R * np.tan(theta / 2)

height, width = sun.shape

x = transform.c + (np.arange(width) + 0.5) * transform.a

y = transform.f + (np.arange(height) + 0.5) * transform.e

cap = (
    x[None, :]**2
    + y[:, None]**2
    <= radius**2
)

valid = cap & np.isfinite(sun)

illumination = np.where(
    valid,
    np.round(sun * 100, 8),
    np.nan
)

# Accept only the documented PSR classes

psr_valid = cap & ((psr == 0) | (psr == 1))

shadow = psr_valid & (psr == 1)

joint_valid = valid & psr_valid

print("\nGEOGRAPHICAL ANALYSIS")

print("Study radius (km):", radius / 1000)

print("Pixels within polar cap:", np.count_nonzero(cap))

print("Valid illumination pixels:", np.count_nonzero(valid))

print("Excluded corner pixels:", np.count_nonzero(~cap))

print("Anomalous PSR pixels within cap:",
      np.count_nonzero(cap & (psr == 0.5)))

print("Permanent shadow pixels:", np.count_nonzero(shadow))

print("Permanent shadow percentage:",
      100 * np.count_nonzero(shadow)
      / np.count_nonzero(psr_valid))

print("PSR pixels with positive illumination:",
      np.count_nonzero(joint_valid & shadow & (sun > 0)))

print("Zero illumination pixels outside PSR:",
      np.count_nonzero(joint_valid & ~shadow & (sun == 0)))


from matplotlib.colors import ListedColormap

extent = [
    bounds.left / 1000,
    bounds.right / 1000,
    bounds.bottom / 1000,
    bounds.top / 1000
]

# FIGURE 1: Average solar illumination

fig, ax = plt.subplots(figsize=(9, 8))

cmap = plt.get_cmap("inferno").copy()
cmap.set_bad("lightgray")

im = ax.imshow(
    illumination,
    cmap=cmap,
    vmin=0,
    vmax=100,
    extent=extent,
    origin="upper",
    interpolation="nearest"
)

fig.colorbar(
    im,
    ax=ax,
    label="Average solar visibility (%)"
)

ax.set_title("Lunar South Pole: Average Solar Visibility")
ax.set_xlabel("Projected X (km)")
ax.set_ylabel("Projected Y (km)")
ax.set_aspect("equal")

ax.scatter(0, 0, marker="+", color="cyan", s=50)

fig.savefig(
    OUT / "01_illumination_map.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


# FIGURE 2: Permanently shadowed regions

psr_map = np.where(psr_valid, psr, np.nan)

fig, ax = plt.subplots(figsize=(9, 8))

cmap = ListedColormap(["#e5d8b8", "#26396b"])
cmap.set_bad("lightgray")

im = ax.imshow(
    psr_map,
    cmap=cmap,
    vmin=0,
    vmax=1,
    extent=extent,
    origin="upper",
    interpolation="nearest"
)

cbar = fig.colorbar(im, ax=ax, ticks=[0, 1])

cbar.ax.set_yticklabels([
    "Not permanently shadowed",
    "Permanent shadow"
])

ax.set_title("Lunar South Pole: Permanent Shadow Regions")
ax.set_xlabel("Projected X (km)")
ax.set_ylabel("Projected Y (km)")
ax.set_aspect("equal")

fig.savefig(
    OUT / "02_permanent_shadow_map.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nBoth scientific maps saved.")



# STAGE 3: Statistical analysis

values = illumination[valid]

N = values.size

print("\nILLUMINATION STATISTICS")

print("Sample size:", N)
print("Minimum (%):", np.min(values))
print("Mean (%):", np.mean(values))
print("Median (%):", np.median(values))
print("Maximum (%):", np.max(values))
print("Standard deviation (%):", np.std(values))

print("\nPERCENTILES")

for p in [1, 5, 10, 25, 50, 75, 90, 95, 99, 99.9]:

    result = np.percentile(values, p)

    print(f"P{p}: {result:.4f}%")



print("\nHIGH ILLUMINATION ANALYSIS")

pixel_area = abs(transform.a * transform.e) / 1e6

for threshold in [50, 60, 70, 80, 90]:

    count = np.count_nonzero(values > threshold)

    fraction = count / N * 100

    area = count * pixel_area

    print(f"\nAbove {threshold}% visibility")
    print(f"Pixel count: {count}")
    print(f"Percentage of polar cap: {fraction:.6f}%")
    print(f"Projected area: {area:.4f} km2")



# Generate illumination histogram

bins = np.arange(0, 101, 1)

counts, edges = np.histogram(values, bins=bins)

percentages = counts / N * 100

assert counts.sum() == N

fig, ax = plt.subplots(figsize=(10, 5))

ax.bar(
    edges[:-1],
    percentages,
    width=1,
    align="edge",
    color="steelblue"
)

ax.axvline(
    np.mean(values),
    color="red",
    linestyle="--",
    label=f"Mean: {np.mean(values):.2f}%"
)

ax.axvline(
    np.median(values),
    color="black",
    linestyle=":",
    label=f"Median: {np.median(values):.2f}%"
)

ax.set_xlabel("Average solar visibility (%)")
ax.set_ylabel("Percentage of valid pixels per bin")
ax.set_title("Illumination Distribution: 85°S to 90°S")

ax.set_xlim(0, 100)

ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()

fig.savefig(
    OUT / "03_illumination_histogram.png",
    dpi=300
)

plt.close(fig)

print("\nHistogram saved.")



from matplotlib.colors import BoundaryNorm

threshold_map = np.full(
    sun.shape,
    np.nan,
    dtype=np.float32
)

threshold_map[valid] = 0

threshold_map[valid & (illumination > 70)] = 1

threshold_map[valid & (illumination > 80)] = 2

threshold_map[valid & (illumination > 90)] = 3

cmap = ListedColormap([
    "#262626",
    "#e69f00",
    "#00c8ff",
    "#ffffff"
])

cmap.set_bad("lightgray")

norm = BoundaryNorm(
    [-0.5, 0.5, 1.5, 2.5, 3.5],
    cmap.N
)

fig, ax = plt.subplots(figsize=(9, 8))

im = ax.imshow(
    threshold_map,
    cmap=cmap,
    norm=norm,
    extent=extent,
    origin="upper",
    interpolation="nearest"
)

cbar = fig.colorbar(
    im,
    ax=ax,
    ticks=[0, 1, 2, 3]
)

cbar.ax.set_yticklabels([
    "0 to 70%",
    "Above 70 to 80%",
    "Above 80 to 90%",
    "Above 90%"
])

ax.set_title("High Solar Visibility Regions")
ax.set_xlabel("Projected X (km)")
ax.set_ylabel("Projected Y (km)")
ax.set_aspect("equal")

fig.savefig(
    OUT / "04_threshold_map.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Threshold map saved.")



# Improved high visibility location map

mask_70 = valid & (illumination > 70) & (illumination <= 80)

mask_80 = valid & (illumination > 80)

rows70, cols70 = np.where(mask_70)

rows80, cols80 = np.where(mask_80)

print("\nVISUALISATION CHECK")

print("70 to 80% pixels:", len(rows70))
print("Above 80% pixels:", len(rows80))

assert len(rows70) == 212
assert len(rows80) == 19

fig, ax = plt.subplots(figsize=(10, 10))

ax.imshow(
    illumination,
    cmap="gray",
    vmin=0,
    vmax=100,
    extent=extent,
    origin="upper",
    interpolation="nearest"
)

ax.scatter(
    x[cols70] / 1000,
    y[rows70] / 1000,
    s=12,
    color="orange",
    label="Above 70 to 80%"
)

ax.scatter(
    x[cols80] / 1000,
    y[rows80] / 1000,
    s=22,
    color="cyan",
    label="Above 80%"
)

ax.scatter(0, 0, marker="+", color="red", label="South Pole")

ax.set_title("High Solar Visibility Pixel Locations")
ax.set_xlabel("Projected X (km)")
ax.set_ylabel("Projected Y (km)")
ax.set_aspect("equal")
ax.legend()

fig.savefig(
    OUT / "05_high_visibility_locations.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Improved location map saved.")



# STAGE 4: Connected high visibility regions

high = valid & (illumination > 70)

structure = np.ones((3, 3), dtype=int)

labels, num_regions = ndimage.label(
    high,
    structure=structure
)

sizes = np.bincount(labels[high])

sizes[0] = 0

assert sizes.sum() == 231

region_ids = np.argsort(sizes[1:])[::-1] + 1

print("\nCONNECTED REGION ANALYSIS")

print("Total regions:", num_regions)

print("Isolated pixels:", np.count_nonzero(sizes == 1))

print("Largest region pixel count:", sizes.max())

print("Largest region area (km2):",
      sizes.max() * pixel_area)


# Lunar coordinate transformation

projected_crs = CRS.from_wkt(crs.to_wkt())

geographic_crs = projected_crs.geodetic_crs

to_lonlat = Transformer.from_crs(
    projected_crs,
    geographic_crs,
    always_xy=True
)

to_xy = Transformer.from_crs(
    geographic_crs,
    projected_crs,
    always_xy=True
)

# Check coordinate orientation using Shackleton

sx, sy = to_xy.transform(129.78, -89.67)

print("\nSHACKLETON REFERENCE CHECK")

print("Expected X (km):", sx / 1000)
print("Expected Y (km):", sy / 1000)


import csv

high_rows, high_cols = np.where(high)

high_labels = labels[high_rows, high_cols]

high_values = illumination[high_rows, high_cols]

candidates = []

for rank, region_id in enumerate(region_ids, 1):

    selected = high_labels == region_id

    rows = high_rows[selected]
    cols = high_cols[selected]

    region_values = high_values[selected]

    peak_index = np.argmax(region_values)

    px = x[cols[peak_index]]
    py = y[rows[peak_index]]

    lon, lat = to_lonlat.transform(px, py)

    candidate = {
        "Rank": rank,
        "Pixels": len(rows),
        "Area_km2": len(rows) * pixel_area,
        "Mean_visibility": np.mean(region_values),
        "Peak_visibility": np.max(region_values),
        "Latitude": lat,
        "Longitude_E": lon % 360,
        "X_km": px / 1000,
        "Y_km": py / 1000
    }

    candidates.append(candidate)

assert sum(c["Pixels"] for c in candidates) == 231

print("\nTOP 10 REGIONS BY AREA")

for candidate in candidates[:10]:

    for key, value in candidate.items():
        print(f"{key}: {value:.4f}")

    print()

best = max(
    candidates,
    key=lambda c: c["Peak_visibility"]
)

print("HIGHEST VISIBILITY REGION")

for key, value in best.items():
    print(f"{key}: {value:.4f}")


with open(
    OUT / "candidate_regions.csv",
    "w",
    newline=""
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(candidates[0].keys())
    )

    writer.writeheader()

    writer.writerows(candidates)

print("\nCandidate region data saved.")



# STAGE 5: Literature comparison

from pyproj import Geod

moon = Geod(a=1737400, b=1737400)

references = [
    ("Connecting Ridge C1", 2, -89.4505, 222.84, 81.3),
    ("Connecting Ridge C2", 12, -89.3157, 245.94, 80.6),
    ("Shackleton rim", 3, -89.7849, 203.97, 85.5)
]

print("\nLITERATURE VALIDATION")

for name, rank, lat, lon, published in references:

    c = candidates[rank - 1]

    _, _, distance = moon.inv(
        c["Longitude_E"],
        c["Latitude"],
        lon,
        lat
    )

    difference = c["Peak_visibility"] - published

    print("\n", name)

    print(f"Separation: {distance:.2f} m")

    print(f"Our visibility: {c['Peak_visibility']:.3f}%")

    print(f"Published visibility: {published:.3f}%")

    print(f"Difference: {difference:.3f} percentage points")




# Detailed south pole candidate map

fig, ax = plt.subplots(figsize=(10, 9))

im = ax.imshow(
    illumination,
    cmap="inferno",
    vmin=0,
    vmax=100,
    extent=extent,
    origin="upper",
    interpolation="nearest"
)

fig.colorbar(
    im,
    ax=ax,
    label="Solar visibility (%)"
)

ax.scatter(
    x[cols70] / 1000,
    y[rows70] / 1000,
    color="orange",
    s=15,
    label="Above 70 to 80%"
)

ax.scatter(
    x[cols80] / 1000,
    y[rows80] / 1000,
    color="cyan",
    s=25,
    label="Above 80%"
)

for name, rank, lat, lon, published in references:

    px, py = to_xy.transform(lon, lat)

    ax.scatter(
        px / 1000,
        py / 1000,
        marker="s",
        s=100,
        facecolors="none",
        edgecolors="lime"
    )

    ax.annotate(
        name,
        (px / 1000, py / 1000),
        xytext=(8, 8),
        textcoords="offset points",
        color="white",
        fontsize=9
    )

ax.scatter(
    0, 0,
    marker="+",
    color="red",
    s=80,
    label="South Pole"
)

ax.set_xlim(-25, 25)
ax.set_ylim(-25, 25)

ax.set_aspect("equal")

ax.set_xlabel("Projected X (km)")
ax.set_ylabel("Projected Y (km)")

ax.set_title(
    "Lunar South Pole: Candidate Region Comparison"
)

ax.legend(loc="upper right")

fig.savefig(
    OUT / "06_literature_comparison.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nLiterature comparison map saved.")
