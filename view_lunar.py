
from pathlib import Path
import rasterio
import matplotlib.pyplot as plt

data_folder = Path(__file__).parent / "data"

files = list(data_folder.rglob("*.tiff"))
files += list(data_folder.rglob("*.tif"))

for file in files:
    with rasterio.open(file) as src:
        data = src.read(1, masked=True)

        print("\nFile:", file.name)
        print("Dimensions:", src.shape)
        print("Resolution:", src.res)
        print("CRS:", src.crs)
        print("Scale:", src.scales)
        print("Offset:", src.offsets)
        print("NoData:", src.nodata)

        plt.figure(figsize=(8, 8))
        plt.imshow(data, cmap="gray")
        plt.colorbar(label="Raw pixel value")
        plt.title(file.stem)

if not files:
    print("No TIFF files found in data folder.")
else:
    plt.show()
