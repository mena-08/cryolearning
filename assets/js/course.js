/* =======================================================================
   The course manifest: the single source of truth for what chapters exist
   and in what order. The sidebar, the previous/next links, the landing
   page and the progress ticks are all generated from this file by
   shell.js and home.js.

   To add a chapter: create chapters/<slug>/ (see README) and add one
   entry below. To reorder or regroup: move entries. Nothing else changes.

     id     the <article id> and <body data-chapter>; prefixes section and widget ids
     slug   folder name under chapters/
     num    label shown in the sidebar (optional)
     short  sidebar label          title  full title
     blurb  one sentence for the landing page
     mins   rough reading time (optional)
   ======================================================================= */
window.COURSE = {
  title: 'Cryo-EM & Cryo-ET',
  tagline: 'interactive course',
  parts: [
    {
      title: 'Visual primer', badge: 'start here',
      intro: 'Eight animated chapters that build the whole picture with almost no equations: what the microscope is, ' +
             'why its images look the way they do, and how thousands of noisy pictures become a 3-D structure.',
      chapters: [
        { id: 'p01', num: 'P1', slug: 'p01-why-electrons', short: 'Why electrons?', title: 'Why electrons?', mins: 20,
          blurb: 'What it takes to see a molecule, why light and X-rays fall short, and the price electrons make you pay.' },
        { id: 'p02', num: 'P2', slug: 'p02-inside-the-microscope', short: 'Inside the microscope', title: 'Inside the microscope', mins: 35,
          blurb: 'Follow one electron from the gun, through the lenses and the sample, to a single count on the detector.' },
        { id: 'p03', num: 'P3', slug: 'p03-waves-and-fourier', short: 'Waves & Fourier', title: 'Waves and Fourier transforms, by eye', mins: 35,
          blurb: 'Every image is a sum of waves. Build pictures from sine waves and learn to read reciprocal space.' },
        { id: 'p04', num: 'P4', slug: 'p04-image-formation', short: 'How an image forms', title: 'How an image forms', mins: 40,
          blurb: 'Wave propagation, phase shifts, defocus and the contrast transfer function, one animation at a time.' },
        { id: 'p05', num: 'P5', slug: 'p05-samples-and-dose', short: 'Samples, ice & dose', title: 'Samples, ice and the dose budget', mins: 30,
          blurb: 'Why biology has to be frozen in glass-like ice, what a grid is, and why every electron counts.' },
        { id: 'p06', num: 'P6', slug: 'p06-tomography', short: 'Tomography', title: 'Tomography: 3-D from tilted views', mins: 35,
          blurb: 'Tilt, record, back-project. Watch a tomogram assemble and see what the missing wedge does to it.' },
        { id: 'p07', num: 'P7', slug: 'p07-single-particles', short: 'Single particles', title: 'Single particles: 3-D from many copies', mins: 35,
          blurb: 'Pick, align, classify, average, reconstruct: how hundreds of thousands of noisy particle images become a near-atomic map.' },
        { id: 'p08', num: 'P8', slug: 'p08-crystals-and-microed', short: 'Crystals & MicroED', title: 'Crystals, helices and MicroED', mins: 25,
          blurb: 'When molecules are ordered: 2-D crystals, helical tubes and electron diffraction from microcrystals.' },
      ],
    },
    {
      title: 'In-depth course',
      intro: 'The same ground with the physics written out: derivations, worked numbers and quantitative widgets. Begin with the map and the toolkit.',
      chapters: [
        { id: 'ch00', slug: 'ch00-start-here', short: 'Course map', title: 'Start here: the shape of the field',
          blurb: 'The pipeline, the numbers that run the field, and the notation used in every later chapter.' },
        { id: 'ch90', slug: 'ch90-fourier-toolkit', short: 'Fourier toolkit', title: 'A Fourier toolkit for cryo-EM',
          blurb: 'Transforms, convolution, correlation, sampling and filters, with the conventions written out.' },
      ],
    },
    {
      title: 'Part I \u2014 The instrument',
      chapters: [
        { id: 'ch01', num: '1', slug: 'ch01-electrons-and-optics', short: 'Electrons and optics', title: 'Electrons, waves and the TEM column',
          blurb: 'Relativistic wavelength, coherence, magnetic lenses and their aberrations, derived from first principles.' },
        { id: 'ch02', num: '2', slug: 'ch02-detectors-and-dose', short: 'Detectors and dose', title: 'Detectors and the dose problem',
          blurb: 'MTF, DQE, counting versus integrating, coincidence loss and the conversions between dose units.' },
      ],
    },
    {
      title: 'Part II \u2014 Specimen & electron',
      chapters: [
        { id: 'ch03', num: '3', slug: 'ch03-specimens-and-ice', short: 'Specimens & ice', title: 'Specimens, vitrification and sample geometry',
          blurb: 'Vitreous ice, cooling rates, the air\u2013water interface, ice thickness and cryo-FIB lamellae.' },
        { id: 'ch04', num: '4', slug: 'ch04-phase-object', short: 'Phase object', title: 'Electron-specimen interaction and the phase object',
          blurb: 'Cross sections, mean free paths, the projected potential and where amplitude contrast comes from.' },
        { id: 'ch05', num: '5', slug: 'ch05-multiple-scattering', short: 'Multiple scattering', title: 'Multiple and dynamical scattering',
          blurb: 'Multislice, the Fresnel propagator, Ewald-sphere curvature and the case for energy filtering.' },
      ],
    },
    {
      title: 'Part III \u2014 Image formation',
      chapters: [
        { id: 'ch06', num: '6', slug: 'ch06-ctf', short: 'CTF', title: 'The contrast transfer function',
          blurb: 'The aberration function derived, envelopes, Thon-ring fitting, CTF correction and phase plates.' },
        { id: 'ch07', num: '7', slug: 'ch07-motion-and-dose', short: 'Motion & dose', title: 'Beam-induced motion and dose weighting',
          blurb: 'Why the specimen moves, frame alignment, Bayesian polishing and the optimal exposure filter.' },
      ],
    },
    {
      title: 'Part IV \u2014 Images to structures',
      chapters: [
        { id: 'ch08', num: '8', slug: 'ch08-particles-to-3d', short: 'From particles to 3D', title: 'Single-particle analysis: from particles to a 3D map',
          blurb: 'Picking, 2-D classification, the projection-slice theorem, likelihood refinement and heterogeneity.' },
        { id: 'ch09', num: '9', slug: 'ch09-resolution-and-validation', short: 'Resolution, validation', title: 'Resolution, noise and validation',
          blurb: 'SNR, the Rose criterion, FSC thresholds, gold-standard refinement, B-factors and map\u2013model checks.' },
      ],
    },
    {
      title: 'Part V \u2014 Cryo-electron tomography',
      chapters: [
        { id: 'ch10', num: '10', slug: 'ch10-cryo-et-tilt-series', short: 'Cryo-ET: tilt series', title: 'Cryo-ET: tilt series, missing wedge and reconstruction',
          blurb: 'Tilt schemes, alignment, weighted back-projection, SIRT, the missing wedge and the CTF under tilt.' },
        { id: 'ch11', num: '11', slug: 'ch11-subtomogram-averaging', short: 'Subtomogram averaging', title: 'Subtomogram averaging and in-situ structural biology',
          blurb: 'Template matching, 3-D CTF, filling the wedge by averaging, and what a lamella can deliver.' },
      ],
    },
    {
      title: 'Part VI \u2014 At the microscope',
      chapters: [
        { id: 'ch12', num: '12', slug: 'ch12-sample-quality', short: 'Sample quality', title: 'Sample quality and the road to cryo',
          blurb: 'Biophysical checks, buffers, membrane-protein belts, crosslinking and negative stain as a gate.' },
        { id: 'ch13', num: '13', slug: 'ch13-grid-preparation', short: 'Grid preparation', title: 'Grid preparation in practice',
          blurb: 'Glow discharge, supports, the plunge-freeze cycle, thin-film physics and preferred orientation.' },
        { id: 'ch14', num: '14', slug: 'ch14-microscope-session', short: 'Microscope session', title: 'The microscope session',
          blurb: 'Reading ice, setting up the optics, image shift, defocus range, exposure and throughput arithmetic.' },
      ],
    },
    {
      title: 'Part VII \u2014 Running a project',
      chapters: [
        { id: 'ch15', num: '15', slug: 'ch15-spa-pipeline', short: 'SPA pipeline', title: 'Running the single-particle pipeline',
          blurb: 'Every processing step from movie import to a sharpened map, with the failure signatures of each.' },
        { id: 'ch16', num: '16', slug: 'ch16-cryo-et-pipeline', short: 'cryo-ET pipeline', title: 'Running the cryo-ET pipeline',
          blurb: 'Correlative targeting, lamella milling, acquisition, alignment, denoising and subtomogram averaging.' },
      ],
    },
  ],
};
