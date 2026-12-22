# GDS viewer

A GDSII layout viewer that runs in the browser. Open a `.gds` or `.gds.gz` file to orbit the layer stack, flatten it to a plan view, pull the layers apart, measure, and pick shapes. Files are read on your own computer and are not uploaded.

**Signals** recovers the circuit from the shapes and simulates it:

1. Poly over diffusion makes a transistor; it is PMOS when it sits in an n-well.
2. Touching metal and vias join shapes into nets. Text labels name the ports and supplies.
3. Each cell is solved from its own transistors as 0, 1 or X, with one delay step per cell.

Set inputs or randomise them, clock the design, see which transistors are on, and trace the path that last switched any output.

## Run it

It is a static site with no build step. Serve the folder and open it:

```
python3 -m http.server
```

On GitHub, turn on Pages for the main branch, root folder.

## Check it

`node test/aes_check.js` extracts `aes_core.gds` (Sky130) and compares its output with two published FIPS-197 AES-128 vectors.

## Limits

- Signals needs a known process stack. Only Sky130 has been tested; the GF180MCU, FreePDK45 and IHP SG13G2 layer maps are untested.
- Supply metal must carry labels such as `VPWR`/`VGND` or `VDD`/`VSS`.
- It is a logic simulation. Delays are counted in cells, not nanoseconds, and there is no analogue behaviour.
- A transistor whose poly and diffusion are drawn in different cells is not found.
- OASIS files are not supported. Export them as GDSII first.

## License

The code is under the [MIT License](LICENSE). The example layout `aes_core.gds` contains standard cells from the SkyWater Sky130 PDK, which keep their own license.
