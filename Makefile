.PHONY: build release test install screenshots soak clean

build:
	cargo build --release

release: build

test:
	cargo test --workspace --release

install: release
	./deploy/install.sh

# Dump the live world to cell grids and rasterise screenshots (needs the daemon running).
screenshots:
	@mkdir -p screenshots
	planet-tui --dump-cells /tmp/terra_biomes.json --dump-width 160 --dump-height 45 --layer 4
	python3 scripts/render_cells_png.py /tmp/terra_biomes.json screenshots/01_biomes.png
	planet-tui --dump-cells /tmp/terra_elev.json --dump-width 160 --dump-height 45 --layer 3
	python3 scripts/render_cells_png.py /tmp/terra_elev.json screenshots/02_elevation.png
	planet-tui --dump-cells /tmp/terra_wind.json --dump-width 160 --dump-height 45 --layer 9
	python3 scripts/render_cells_png.py /tmp/terra_wind.json screenshots/03_wind.png
	planet-tui --dump-cells /tmp/terra_temp.json --dump-width 160 --dump-height 45 --layer 0
	python3 scripts/render_cells_png.py /tmp/terra_temp.json screenshots/04_temperature.png
	planet-tui --dump-cells /tmp/terra_rain.json --dump-width 160 --dump-height 45 --layer 1
	python3 scripts/render_cells_png.py /tmp/terra_rain.json screenshots/05_precipitation.png
	planet-tui --dump-cells /tmp/terra_map.json --dump-width 160 --dump-height 45 --layer 4 --dump-map
	python3 scripts/render_cells_png.py /tmp/terra_map.json screenshots/06_map.png
	planet-tui --dump-cells /tmp/terra_tect.json --dump-width 160 --dump-height 45 --layer 10
	python3 scripts/render_cells_png.py /tmp/terra_tect.json screenshots/07_tectonics.png
	planet-tui --dump-cells /tmp/terra_curr.json --dump-width 160 --dump-height 45 --layer 11
	python3 scripts/render_cells_png.py /tmp/terra_curr.json screenshots/08_currents.png
	planet-tui --dump-cells /tmp/terra_deep.json --dump-width 160 --dump-height 45 --layer 12
	python3 scripts/render_cells_png.py /tmp/terra_deep.json screenshots/09_deep_ocean.png
	planet-tui --dump-cells /tmp/terra_ice.json --dump-width 160 --dump-height 45 --layer 13
	python3 scripts/render_cells_png.py /tmp/terra_ice.json screenshots/10_ice_sheets.png
	planet-tui --dump-cells /tmp/terra_upper.json --dump-width 160 --dump-height 45 --layer 14
	python3 scripts/render_cells_png.py /tmp/terra_upper.json screenshots/11_upper_air.png
	planet-tui --dump-cells /tmp/terra_marine.json --dump-width 160 --dump-height 45 --layer 15 --dump-lon=-140 --dump-lat 5
	python3 scripts/render_cells_png.py /tmp/terra_marine.json screenshots/12_marine_life.png
	planet-tui --dump-cells /tmp/terra_soil.json --dump-width 160 --dump-height 45 --layer 16
	python3 scripts/render_cells_png.py /tmp/terra_soil.json screenshots/13_soil_fire.png
	planet-tui --dump-cells /tmp/terra_volcano.json --dump-width 160 --dump-height 45 --layer 17
	python3 scripts/render_cells_png.py /tmp/terra_volcano.json screenshots/14_volcanism.png
	planet-tui --dump-cells /tmp/terra_bgc.json --dump-width 160 --dump-height 45 --layer 18 --dump-lon=-140 --dump-lat 5
	python3 scripts/render_cells_png.py /tmp/terra_bgc.json screenshots/15_ocean_bgc.png
	planet-tui --dump-cells /tmp/terra_eco.json --dump-width 160 --dump-height 45 --layer 19
	python3 scripts/render_cells_png.py /tmp/terra_eco.json screenshots/16_ecosystems.png
	planet-tui --dump-cells /tmp/terra_deepcurr.json --dump-width 160 --dump-height 45 --layer 20 --dump-lon=-140 --dump-lat 5
	python3 scripts/render_cells_png.py /tmp/terra_deepcurr.json screenshots/17_deep_currents.png
	planet-tui --dump-cells /tmp/terra_cloudwater.json --dump-width 160 --dump-height 45 --layer 21 --dump-lon=-140 --dump-lat 5
	python3 scripts/render_cells_png.py /tmp/terra_cloudwater.json screenshots/18_cloud_water.png
	planet-tui --dump-cells /tmp/terra_hydro.json --dump-width 160 --dump-height 45 --layer 22 --dump-lon=-140 --dump-lat 5
	python3 scripts/render_cells_png.py /tmp/terra_hydro.json screenshots/19_hydrology.png
	planet-tui --dump-cells /tmp/terra_civ.json --dump-width 160 --dump-height 45 --layer 23 --dump-lon=10 --dump-lat 22
	python3 scripts/render_cells_png.py /tmp/terra_civ.json screenshots/20_civilisation.png

# Long soak + checkpoint restart/corruption recovery check.
soak:
	cargo run --release -p planet-core --example soak_check -- 360 180 20261227 730 60 12

clean:
	cargo clean
