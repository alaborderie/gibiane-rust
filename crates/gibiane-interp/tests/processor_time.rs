//! `TEMPS 'CPU'` counts the whole process: this test needs one of its own.
#![cfg(target_os = "linux")]
mod common;
use common::Scalars;
use std::time::Duration;

/// The program waits while its reader sleeps, then computes. Waiting must cost no
/// processor time and computing must, on one processor as on several.
#[test]
fn processor_time_is_not_the_elapsed_time() {
    const WAIT: Duration = Duration::from_millis(600);
    let mut lines = Vec::new();
    let report = gibiane_interp::run(
        "OPTI ECHO 0 ; TEMPS 'ZERO' ; MESS 'WAIT' ; T1 = TEMPS 'CPU' ; TEMPS ;
         REPE B 1000000 ; SI ((TEMPS 'CPU') >EG (T1 + 200)) ; QUIT B ; FINS ; FIN B ;
         T2 = TEMPS 'CPU' ; TEMPS 'ZERO' ; T3 = TEMPS 'CPU' ;",
        |line| {
            if line.trim() == "WAIT" {
                std::thread::sleep(WAIT);
            }
            lines.push(line.to_owned());
        },
    );
    assert!(report.error.is_none(), "{:?}", report.error);
    let elapsed: i64 = lines
        .iter()
        .find_map(|l| l.trim().strip_prefix("temps ecoule : ")?.strip_suffix(" ms")?.parse().ok())
        .expect("no elapsed time");
    assert!(elapsed >= 600, "{elapsed} ms elapsed");
    let (waited, computed, restarted) = (report.int("T1"), report.int("T2"), report.int("T3"));
    assert!((0..300).contains(&waited), "{waited} ms used while waiting {elapsed} ms");
    assert!(computed >= waited + 200, "{waited} ms used, then {computed} ms");
    assert!((0..100).contains(&restarted), "{restarted} ms used after a restart");
}
