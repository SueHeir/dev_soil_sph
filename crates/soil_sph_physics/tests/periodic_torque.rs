#[path = "common/periodic_body.rs"]
mod periodic_body;

use soil_core::{CommResource, SingleProcessComm};

fn check(width: f64) {
    let torque =
        |x| periodic_body::loads(CommResource(Box::new(SingleProcessComm::new())), x, width).1;
    let middle = torque(0.35);
    let across = torque(0.95);
    for d in 0..3 {
        assert!(
            (across[d] - middle[d]).abs() <= 1e-12,
            "got {across:?}, expected {middle:?}"
        );
    }
}

#[test]
fn periodic_torque_narrow() {
    check(0.3);
}

#[test]
fn periodic_torque_wide() {
    check(0.9);
}

#[test]
fn interior_torque_preserves_position_bits() {
    let x = 0.35;
    let width = 0.9;
    let (_, torque) =
        periodic_body::loads(CommResource(Box::new(SingleProcessComm::new())), x, width);
    let expected = ((x - width / 3.) - x) * 9. + ((x + 2. * width / 3.) - x) * 7.;
    assert_eq!(torque[2].to_bits(), expected.to_bits());
}
