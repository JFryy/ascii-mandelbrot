mod cli;
mod mandelbrot_zoom;

use std::io::{self, IsTerminal, Write};
use std::process::ExitCode;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use cli::Options;
use crossterm::cursor::{Hide, MoveTo, Show};
use crossterm::event::{self, Event, KeyCode, KeyEventKind, KeyModifiers};
use crossterm::style::{Color, Print, ResetColor, SetForegroundColor};
use crossterm::terminal::{self, Clear, ClearType, EnterAlternateScreen, LeaveAlternateScreen};
use crossterm::{execute, queue};
use mandelbrot_zoom::Zoom;

/// Mandelbrot magnification doublings per second at medium speed.
const ZOOM_RATE: f64 = 0.5;
/// Longest step one frame may take, so a slow frame cannot outrun the steering.
const MAX_STEP: f64 = 0.25;

/// Centre of a cell in screen units: y is up and the shorter half-side is 1.
pub(crate) fn cell_center(col: usize, row: usize, width: usize, rows: usize) -> (f64, f64) {
    let scale = (width as f64).min(2.0 * rows as f64).max(1.0);
    let x = (2.0 * col as f64 + 1.0 - width as f64) / scale;
    let y = 2.0 * (rows as f64 - 2.0 * row as f64 - 1.0) / scale;
    (x, y)
}

struct Screen;

impl Screen {
    fn enter() -> io::Result<Self> {
        terminal::enable_raw_mode()?;
        let screen = Self;
        execute!(
            io::stdout(),
            EnterAlternateScreen,
            Hide,
            Clear(ClearType::All)
        )?;
        Ok(screen)
    }
}

impl Drop for Screen {
    fn drop(&mut self) {
        let _ = execute!(io::stdout(), ResetColor, Show, LeaveAlternateScreen);
        let _ = terminal::disable_raw_mode();
    }
}

fn draw(
    out: &mut impl Write,
    size: (u16, u16),
    opt: &Options,
    frame: &[f64],
    status: &str,
) -> io::Result<()> {
    let (width, height) = size;
    if width == 0 || height == 0 {
        return Ok(());
    }
    let rows = height - 1;
    // Smooth ramp from near-black through midnight, violet, and glacial blue to ice white.
    const INK: &[u8] = &[
        233, 17, 53, 54, 55, 61, 62, 68, 74, 110, 111, 117, 153, 189, 195, 231,
    ];
    let glyphs = b"   .,'`-:;~+=!itxcoO0QWM#@";
    let mut last = None;
    for row in 0..rows {
        queue!(out, MoveTo(0, row))?;
        for col in 0..width {
            let cell = usize::from(row) * usize::from(width) + usize::from(col);
            let tone = frame[cell].clamp(0.0, 1.0);
            let level = (tone * (glyphs.len() - 1) as f64).round() as usize;
            if opt.color && glyphs[level] != b' ' {
                let ink = INK[(tone * (INK.len() - 1) as f64).round() as usize];
                if last != Some(ink) {
                    queue!(out, SetForegroundColor(Color::AnsiValue(ink)))?;
                    last = Some(ink);
                }
            }
            out.write_all(&glyphs[level..=level])?;
        }
    }
    queue!(
        out,
        ResetColor,
        MoveTo(0, rows),
        Clear(ClearType::CurrentLine),
        Print(&status[..status.len().min(width as usize)])
    )?;
    out.flush()
}

const TICK: Duration = Duration::from_millis(50);

fn restart_due(depth: f64, render: Duration, baseline: Duration, slow_frames: &mut u8) -> bool {
    *slow_frames = if render > baseline.max(TICK) * 2 {
        slow_frames.saturating_add(1)
    } else {
        0
    };
    depth >= 200.0 || *slow_frames >= 4
}

fn animate(opt: Options) -> io::Result<()> {
    if !io::stdin().is_terminal() || !io::stdout().is_terminal() {
        return Err(io::Error::other(
            "interactive input and output terminals required",
        ));
    }
    let _screen = Screen::enter()?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    let mut baseline = None;
    let mut restart = false;
    let mut size = terminal::size()?;
    let mut paused = false;
    let mut step = 0.0;
    let mut slow_frames = 0;
    let mut dirty = true;
    let mut seed = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(1, |now| now.as_nanos() as u64);
    let mut zoom = Zoom::new(seed);
    loop {
        let start = Instant::now();
        if dirty || !paused {
            if restart && !paused {
                seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
                zoom = Zoom::new(seed);
                step = 0.0;
                slow_frames = 0;
                baseline = None;
                restart = false;
            }
            let (width, rows) = (usize::from(size.0), usize::from(size.1.saturating_sub(1)));
            let cells = zoom.advance(ZOOM_RATE * step, width, rows);
            if !paused && width != 0 && rows != 0 {
                let render = start.elapsed();
                restart = restart_due(
                    zoom.depth(),
                    render,
                    *baseline.get_or_insert(render),
                    &mut slow_frames,
                );
            }
            let mut status = format!("Mandelbrot 2^{:.1}x", zoom.depth());
            if paused {
                status += " [paused]";
            }
            status += " | Space: pause  q: quit";
            draw(&mut out, size, &opt, &cells, &status)?;
            dirty = false;
        }
        let input = if paused || event::poll(TICK.saturating_sub(start.elapsed()))? {
            Some(event::read()?)
        } else {
            None
        };
        step = if paused {
            0.0
        } else {
            start.elapsed().as_secs_f64().min(MAX_STEP) * opt.speed
        };
        match input {
            Some(Event::Resize(w, h)) => {
                size = (w, h);
                baseline = None;
                slow_frames = 0;
                dirty = true;
            }
            Some(Event::Key(key)) if key.kind == KeyEventKind::Press => match key.code {
                KeyCode::Char('q') | KeyCode::Esc => break,
                KeyCode::Char('c') if key.modifiers.contains(KeyModifiers::CONTROL) => break,
                KeyCode::Char(' ') => {
                    paused = !paused;
                    step = 0.0;
                    dirty = true;
                }
                _ => {}
            },
            _ => {}
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    match cli::parse(std::env::args().skip(1)) {
        Ok(Some(opt)) => match animate(opt) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                eprintln!("ascii-mandelbrot: {err}");
                ExitCode::FAILURE
            }
        },
        Ok(None) => {
            println!("{}", cli::HELP);
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("ascii-mandelbrot: {err}\nTry --help for usage.");
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod restart_tests {
    use super::*;

    #[test]
    fn requires_consecutive_slow_frames_or_depth_cap() {
        let mut streak = 0;
        let slow = TICK * 3;
        assert!(!restart_due(1.0, slow, TICK, &mut streak));
        assert!(!restart_due(1.0, TICK * 2, TICK, &mut streak));
        for _ in 0..3 {
            assert!(!restart_due(199.9, slow, TICK, &mut streak));
        }
        assert!(restart_due(199.9, slow, TICK, &mut streak));
        assert!(!restart_due(1.0, slow, slow, &mut streak));
        assert!(restart_due(200.0, Duration::ZERO, TICK, &mut streak));
    }
}
