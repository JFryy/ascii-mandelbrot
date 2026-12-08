# ascii-mandelbrot

Animated ASCII Mandelbrot fractal zoom in the terminal.

![ascii-mandelbrot demo](assets/demo.webp)

## Usage

```sh
cargo run --release
```

Options:
- `--speed slow|medium|fast` - animation speed (default: `medium`)
- `--no-color` - render with ASCII shades only
- `-h, --help` - show help

Controls:
- `Space` - pause or resume
- `q`, `Esc`, or `Ctrl+C` - quit

## License

GPL-3.0-only
