#[derive(Debug)]
pub struct Options {
    pub speed: f64,
    pub color: bool,
}

pub const HELP: &str = "Animated Mandelbrot fractal

Usage: ascii-mandelbrot [OPTIONS]
  --speed slow|medium|fast       Animation speed (default: medium)
  --no-color                     Render with ASCII shades only
  -h, --help                     Show this help

Space pauses or resumes, and q or Esc quits.";

pub fn parse(mut args: impl Iterator<Item = String>) -> Result<Option<Options>, String> {
    let mut opt = Options {
        speed: 1.0,
        color: true,
    };
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => return Ok(None),
            "--no-color" => opt.color = false,
            "--speed" => {
                opt.speed = match args.next().as_deref() {
                    Some("slow") => 0.5,
                    Some("medium") => 1.0,
                    Some("fast") => 2.0,
                    _ => return Err("--speed requires slow, medium or fast".into()),
                };
            }
            _ => return Err(format!("unknown argument: {arg}")),
        }
    }
    Ok(Some(opt))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selects_speed_and_color() {
        let args = "--speed slow --no-color";
        let opt = parse(args.split_whitespace().map(String::from))
            .unwrap()
            .unwrap();
        assert_eq!(opt.speed, 0.5);
        assert!(!opt.color);
    }

    #[test]
    fn rejects_unknown_or_incomplete_options() {
        for args in ["--speed", "--speed warp", "--typo"] {
            assert!(parse(args.split_whitespace().map(String::from)).is_err());
        }
    }
}
