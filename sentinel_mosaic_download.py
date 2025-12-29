import geemap
import ee
import json
import os
import webbrowser
from datetime import datetime, timedelta

# Initialize Earth Engine
try:
    ee.Initialize(project='peaceful-elf-482610-g3')
except Exception:
    ee.Authenticate()
    ee.Initialize(project='peaceful-elf-482610-g3')

# Define working directory and paths
work_dir = os.getcwd()
geojson_file = os.path.join(work_dir, 'maasaigpt_aoi_v1.geojson')

# 1. Load Area of Interest
if not os.path.exists(geojson_file):
    print(f"Error: GeoJSON file not found at {geojson_file}")
    exit()

with open(geojson_file) as f:
    roi = ee.Geometry(json.load(f))

# 2. Define Time Range (Past 2 months from today)
end_date = datetime.now()
start_date = end_date - timedelta(days=15)

print(f"Searching for imagery from {start_date.strftime('%Y-%m-%d')} to {end_date.strftime('%Y-%m-%d')}...")

# 3. Filter Sentinel-2 Collection
# Using S2_SR_HARMONIZED (Surface Reflectance)
collection = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(roi)
    .filterDate(start_date, end_date)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 5)))

count = collection.size().getInfo()
print(f"Found {count} Sentinel-2 images matching criteria.")

if count > 0:
    # 4. Create Mosaic
    # mosaic() stitches images together, placing the most recent ones on top (usually).
    mosaic = collection.mosaic().clip(roi)

    # Visualization parameters (RGB)
    # Sentinel-2 SR values are typically 0-10000.
    vis_params = {
        'min': 0.0,
        'max': 3000.0,
        'bands': ['B4', 'B3', 'B2'],
    }

    # 5. Visualize for Verification
    Map = geemap.Map()
    Map.centerObject(roi)
    Map.addLayer(mosaic, vis_params, 'Sentinel-2 Mosaic')

    # Save map to HTML
    html_file = os.path.join(work_dir, "sentinel2_verification.html")
    Map.to_html(html_file)
    print(f"Map saved to: {html_file}")
    webbrowser.open(html_file)

    # 6. Download the Mosaic
    tif_file = os.path.join(work_dir, "sentinel2_mosaic.tif")
    print(f"Downloading mosaic to {tif_file} ...")
    
    geemap.download_ee_image(
        mosaic,
        filename=tif_file,
        scale=10,  # 10m resolution
        region=roi,
        crs='EPSG:4326'
    )
    print("Download complete.")
else:
    print("No images found matching the criteria. Try increasing the cloud threshold or date range.")