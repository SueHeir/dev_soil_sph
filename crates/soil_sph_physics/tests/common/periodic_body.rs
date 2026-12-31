use grass_app::prelude::*;
use soil_core::{
    Atom, AtomDataRegistry, CommResource, Domain, ParticleSimScheduleSet, ParticleStore,
};
use soil_sph_atom::SphAtom;
use soil_sph_physics::{
    sph_rigid_body_accumulate_forces, SphGravity, SphRigidBodies, SphRigidBody,
};

pub fn loads(comm: CommResource, x: f64, width: f64) -> ([f64; 3], [f64; 3]) {
    let mut app = App::new();
    let mut domain = Domain::new();
    domain.boundaries_high = [1.0; 3];
    domain.update_derived();
    assert!(domain.periodic_flags()[0]);
    app.add_resource(domain);
    app.add_resource(Atom::new());
    app.add_resource(AtomDataRegistry::new());
    soil_core::register_atom_data!(&mut app, SphAtom::new());

    let mut bodies = SphRigidBodies::new();
    let id = bodies.add(SphRigidBody::new(
        1,
        3.0,
        [1., 0., 0., 0., 1., 0., 0., 0., 1.],
        [x, 0.5, 0.5],
        [0.; 3],
        [0., 0., 0., 1.], // Half turn: body-frame x offsets have the opposite sign.
        [0.; 3],
    ));
    {
        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
        let mut resource = cell.borrow_mut();
        let atoms = resource.downcast_mut::<Atom>().unwrap();
        for (dx, fy) in [(-width / 3., 9.), (2. * width / 3., 7.)] {
            let wrapped = (x + dx).rem_euclid(1.);
            if (wrapped * comm.size() as f64).floor() as i32 != comm.rank() {
                continue;
            }
            let i = atoms.nlocal() as usize;
            ParticleStore::new(atoms, &registry)
                .push_default_local(2)
                .unwrap();
            atoms.pos[i] = [x + dx, 0.5, 0.5];
            atoms.force[i] = [0., fy, 0.];
            let mut sph = registry.expect_mut::<SphAtom>("periodic body");
            bodies.attach_particles(id, atoms, &mut sph, &[i]);
            atoms.pos[i][0] = wrapped;
        }
    }
    app.add_resource(comm);
    app.add_resource(bodies);
    app.add_resource(SphGravity { g: [0.; 3] });
    app.add_update_system(
        sph_rigid_body_accumulate_forces,
        ParticleSimScheduleSet::PostForce,
    );
    app.organize_systems();
    app.run();
    let result = app.get_resource_ref::<SphRigidBodies>().unwrap();
    let body = &result.bodies[0];
    (body.force, body.torque)
}
