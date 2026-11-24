#include "redux/momfbd/momfbdjob.hpp"
#include "redux/momfbd/solver.hpp"
#include "redux/momfbd/subimage.hpp"
#include "redux/image/zernike.hpp"
#include "redux/util/trace.hpp"

#include "catch.hpp"

#include <cmath>
#include <complex>
#include <random>
#include <vector>

using namespace redux::momfbd;
using namespace redux::image;
using namespace redux::util;
using namespace redux;
using namespace std;

namespace testsuite {

    namespace momfbd {

            // Minimal, self-contained Object+Channel(+diversity Channel)+SubImage rig,
            // bypassing the cfg-file/FITS-driven init path entirely. Mirrors exactly the
            // member-by-member setup that Object::initProcessing/Channel::initProcessing
            // perform, trimmed to what SubImage's metric/gradient machinery actually reads.
            // Declared as a named (not anonymous-namespace) struct, and granted friend
            // access on redux::momfbd::Channel, specifically so it can set up phi_channel/
            // otfNormalization directly rather than needing a full ChannelData+image-stack
            // pass through Channel::initPatch.
            struct TestRig {

                Object::Ptr obj;
                Channel::Ptr chanW, chanD;
                SubImage::Ptr w, d;
                Array<double> window, noiseWindow;
                uint16_t pupilPixels, nModes;
                double wavelength;

                // patchSize deliberately set equal to otfSize (2*pupilPixels) so that
                // Object::calcMetric's "/patchSize^2" and SubImage::metricChange's
                // "/otfSize2" normalizations coincide.
                TestRig( MomfbdJob& job, uint16_t pupPix, const ModeList& modeList, double diversityWaves=0.0 )
                    : window(2*pupPix,2*pupPix), noiseWindow(2*pupPix,2*pupPix),
                      pupilPixels(pupPix), nModes(modeList.size()), wavelength(500e-9) {

                    window = 1.0;
                    noiseWindow = 1.0;

                    obj = job.addObject();
                    obj->pupilPixels = pupilPixels;
                    obj->patchSize = 2*pupilPixels;
                    obj->wavelength = wavelength;
                    obj->weight = 1.0;
                    obj->otfSize = 2*pupilPixels;
                    obj->otfSize2 = obj->otfSize*obj->otfSize;
                    obj->patchSize2 = obj->patchSize*obj->patchSize;

                    obj->P    = rdx_get_shared<complex_t>(obj->otfSize2);
                    obj->Q    = rdx_get_shared<double>(obj->otfSize2);
                    obj->PQ   = rdx_get_shared<complex_t>(obj->otfSize2);
                    obj->PS   = rdx_get_shared<double>(obj->otfSize2);
                    obj->QS   = rdx_get_shared<double>(obj->otfSize2);
                    obj->ftSum = rdx_get_shared<double>(obj->otfSize2);
                    resetAccumulators();

                    double pupilRadius = pupilPixels/2.0;
                    obj->pupil = make_shared<Pupil>( pupilPixels, pupilRadius );    // circular, no central obstruction -> centrosymmetric

                    obj->modes = make_shared<ModeSet>();
                    obj->modes->generate( pupilPixels, pupilRadius, 0.0, modeList, 0 );

                    // Solver::tmp(true) only re-fetches the thread-local pointer, it does not
                    // call init() except on first creation for this thread.
                    // We must call init() explicitly after setSize(), same as
                    // Solver's own constructor does, or stale, wrong-sized buffers get reused
                    // across TestRig instances of different pupil/patch sizes.
                    thread::TmpStorage::setSize( obj->patchSize, pupilPixels );
                    Solver::tmp( true )->init();

                    chanW = obj->addChannel();
                    chanW->otfNormalization = 1.0;
                    chanW->otfNormalizationInv = 1.0;
                    chanW->scaledPupil = rdx_get_shared<double>(pupilPixels*pupilPixels);
                    std::copy_n( obj->pupil->get(), pupilPixels*pupilPixels, chanW->scaledPupil.get() );
                    chanW->phi_channel.resize( pupilPixels, pupilPixels );
                    chanW->phi_channel.zero();
                    w = makeSubImage( *chanW );

                    if( diversityWaves != 0.0 ) {
                        chanD = obj->addChannel();
                        chanD->otfNormalization = 1.0;
                        chanD->otfNormalizationInv = 1.0;
                        chanD->scaledPupil = rdx_get_shared<double>(pupilPixels*pupilPixels);
                        std::copy_n( obj->pupil->get(), pupilPixels*pupilPixels, chanD->scaledPupil.get() );
                        chanD->phi_channel.resize( pupilPixels, pupilPixels );
                        vector<double> defocus( pupilPixels*pupilPixels );
                        Zernike::getZernike( defocus.data(), pupilPixels, pupilRadius, 0, 4u, 0 );   // Noll 4 = defocus
                        double* pcPtr = chanD->phi_channel.get();
                        for( size_t i=0; i<defocus.size(); ++i ) pcPtr[i] = diversityWaves*defocus[i];   // radians directly, modes are unscaled (not divided by wavelength)
                        d = makeSubImage( *chanD );
                    }
                }

                void resetAccumulators( void ) {
                    std::fill_n( obj->P.get(), obj->otfSize2, complex_t(0) );
                    std::fill_n( obj->Q.get(), obj->otfSize2, 0.0 );
                    std::fill_n( obj->PQ.get(), obj->otfSize2, complex_t(0) );
                    std::fill_n( obj->PS.get(), obj->otfSize2, 0.0 );
                    std::fill_n( obj->QS.get(), obj->otfSize2, 0.0 );
                    std::fill_n( obj->ftSum.get(), obj->otfSize2, 0.0 );
                }

                SubImage::Ptr makeSubImage( Channel& ch ) {
                    SubImage::Ptr im( new SubImage( *obj, ch, window, noiseWindow ) );
                    im->setPatchInfo( 0, PointI(0,0), PointF(0,0), obj->patchSize, 0, pupilPixels, nModes );
                    im->grad_step = 1e-4;   // small fraction of a radian, alpha/modes are unscaled here.
                    return im;
                }

                // Recompute phi/PF/OTF (the trial model) at alpha. Uses calcPFOTF() (reads
                // im.phi, writes im.PF *and* im.OTF).
                void setTrialAlpha( SubImage& im, const vector<double>& alpha ) {
                    im.calcPhi( alpha.data(), im.phi.get() );
                    im.calcPFOTF();
                }

                // Inject noiseless point-source "truth" data at alpha: imgFT = D_k = S_k(alpha),
                // using OTF=conj(S). Fixes the *data*. Does not touch any
                // other subimage's trial alpha, so it is safe to call once and then vary the
                // trial alpha independently via setTrialAlpha/accumulate.
                void injectTruth( SubImage& im, const vector<double>& alpha ) {
                    setTrialAlpha( im, alpha );
                    const complex_t* otf = im.OTF.get();
                    complex_t* ft = im.imgFT.get();
                    for( size_t i=0; i<im.otfSize2; ++i ) ft[i] = std::conj( otf[i] );
                }

                // Convenience for tests that want trial and data to always match the same
                // alpha (e.g. the even-mode symmetry check, where L(alpha) is evaluated as
                // "the metric if the point-source object had aberration alpha" directly).
                void setTruth( SubImage& im, const vector<double>& alpha ) {
                    injectTruth( im, alpha );
                }

                void accumulate( SubImage& im ) {
                    im.addPQ( obj->P.get(), obj->Q.get() );
                    const complex_t* ft = im.imgFT.get();
                    double* fts = obj->ftSum.get();
                    for( size_t i=0; i<im.otfSize2; ++i ) fts[i] += std::norm( ft[i] );
                }

                double metric( void ) {
                    obj->calcHelpers();     // PQ,PS,QS from P,Q. Needed before calcVogelWeight
                    obj->calcMetric();
                    return obj->currentMetric;
                }

            };


        // SubImage::metricChange is an exact algebraic identity against a
        // full recomputation of the metric, not an approximation (der:metric-change).
        TEST_CASE( "SubImage::metricChange matches exact recomputation", "[momfbd]" ) {

            MomfbdJob job;
            ModeList modes;
            modes.push_back( ModeID(2) );
            modes.push_back( ModeID(4) );
            TestRig rig( job, 8, modes );

            vector<double> alphaOld = { 0.3, -0.2 };
            vector<double> alphaNew = { -0.5, 0.7 };

            SubImage& im = *rig.w;

            rig.setTruth( im, alphaOld );               // builds im.OTF, im.imgFT at alphaOld
            rig.resetAccumulators();
            rig.accumulate( im );                        // P,Q now hold exactly im's old-OTF contribution

            vector<double> newPhi( im.pupilSize*im.pupilSize );
            im.calcPhi( alphaNew.data(), newPhi.data() );
            vector<complex_t> newOTF( im.otfSize2 );
            im.calcOTF( newOTF.data(), newPhi.data() );

            double predictedChange = im.metricChange( newOTF.data() );

            double before = rig.metric();

            // "after": same data (imgFT unchanged, metricChange holds D fixed), P/Q rebuilt
            // using newOTF instead of the subimage's current OTF.
            std::fill_n( rig.obj->P.get(), rig.obj->otfSize2, complex_t(0) );
            std::fill_n( rig.obj->Q.get(), rig.obj->otfSize2, 0.0 );
            im.addPQ( newOTF.data(), rig.obj->P.get(), rig.obj->Q.get() );
            double after = rig.metric();

            double actualChange = (after - before) * rig.obj->patchSize2 / double(im.otfSize2);
            CHECK( std::fabs(predictedChange - actualChange) < 1E-12*std::max(1.0,std::fabs(actualChange)) );

        }


        // Even-mode-ambiguity: OTF invariant under flipping the sign of every
        // even-radial-order mode together (whatever the mix of odd/even modes
        // actually present, not just one of each), for a non-diversity channel on
        // a centrosymmetric aperture; broken for a diversity channel whose fixed
        // offset is itself an even-order mode (doesn't flip along with the trial).
        //
        // Compared directly at the OTF level, not via the metric: a single image's
        // Vogel metric is identically zero for any trial alpha, not just the true
        // one (Q=|otf|^2, P=data*otf, data=conj(otf_true) => |P|^2/Q=|otf_true|^2=
        // ftSum exactly, regardless of the trial otf, and the W+D two-image case below,
        // where the extra diversity image is what makes the metric non-degenerate at all).
        //
        // The invariance is only exact in the continuum. On any finite pixel grid
        // the discretized pupil/mode shapes aren't perfectly centrosymmetric (the
        // disk boundary rounds to pixels asymmetrically), leaving an O(1/N)-ish
        // residual that shrinks with resolution but never hits machine precision at
        // a practical size (measured directly: ~4.4%/1.6%/0.6%/0.2% relative max-
        // diff at pupilPixels=16/32/64/128). So this checks "invariant to within the
        // expected discretization residual at a realistic pupil size", not bit-exact
        // equality.
        TEST_CASE( "Even-order mode sign ambiguity: W-only invariant, W+D broken", "[momfbd]" ) {

            // Several radial orders mixed together (n=1..4: tip/tilt, defocus/astigmatism,
            // coma/trefoil, spherical/2nd-astig/quadrafoil). Not just one odd + one even
            // mode, so the check can't pass by only exercising a single mode pair.
            ModeList modes;
            for( int noll = 2; noll <= 14; ++noll ) modes.push_back( ModeID(noll) );

            vector<double> alphaTrue( modes.size() ), alphaFlipped( modes.size() );
            for( size_t i = 0; i < modes.size(); ++i ) {
                uint16_t n; int16_t m;
                Zernike::NollToNM( modes[i].mode, n, m );
                alphaTrue[i] = 0.2 + 0.05*i;                        // distinct, nonzero, no accidental symmetry
                alphaFlipped[i] = (n % 2 == 0) ? -alphaTrue[i] : alphaTrue[i];
            }

            const uint16_t pupilPixels = 64;     // realistic size (real jobs: ~20-80, see calculate_pupil_size)
            const double relTol = 0.01;          // comfortably above the measured ~0.5% discretization residual at this size

            auto relMaxDiff = []( const complex_t* a, const complex_t* b, size_t n ) {
                double diff = 0, scale = 0;
                for( size_t i = 0; i < n; ++i ) { diff = std::max( diff, std::abs(a[i]-b[i]) ); scale = std::max( scale, std::abs(a[i]) ); }
                return diff / scale;
            };

            SECTION( "W-only: exact invariance" ) {
                MomfbdJob job;
                TestRig rig( job, pupilPixels, modes, 0.0 );     // no diversity channel
                SubImage& im = *rig.w;

                rig.setTrialAlpha( im, alphaTrue );
                vector<complex_t> otf1( im.OTF.get(), im.OTF.get()+im.otfSize2 );

                rig.setTrialAlpha( im, alphaFlipped );

                CHECK( relMaxDiff( otf1.data(), im.OTF.get(), im.otfSize2 ) < relTol );
            }

            SECTION( "W+D: invariance broken by a nonzero diversity channel" ) {
                MomfbdJob job;
                TestRig rig( job, pupilPixels, modes, 2.0 );     // 2 radians of defocus diversity on D
                SubImage& wIm = *rig.w;
                SubImage& dIm = *rig.d;

                rig.setTrialAlpha( wIm, alphaTrue );
                vector<complex_t> otfW1( wIm.OTF.get(), wIm.OTF.get()+wIm.otfSize2 );
                rig.setTrialAlpha( dIm, alphaTrue );
                vector<complex_t> otfD1( dIm.OTF.get(), dIm.OTF.get()+dIm.otfSize2 );

                rig.setTrialAlpha( wIm, alphaFlipped );
                rig.setTrialAlpha( dIm, alphaFlipped );

                // W alone has no fixed offset, so it's still invariant to within the same
                // discretization residual. The degeneracy only breaks for D, whose fixed
                // diversity offset doesn't flip along with the trial's even modes (that
                // break is a real, order-1 effect, not a discretization artifact).
                CHECK( relMaxDiff( otfW1.data(), wIm.OTF.get(), wIm.otfSize2 ) < relTol );
                CHECK( relMaxDiff( otfD1.data(), dIm.OTF.get(), dIm.otfSize2 ) > 0.1 );
            }

        }


        // ---- Tier 3: gradientVogel vs gradientFiniteDifference, sign+magnitude, per mode,
        //      at and around a known point-source truth (W+D, breaks even-mode degeneracy).
        TEST_CASE( "SubImage::gradientVogel matches gradientFiniteDifference per mode", "[momfbd]" ) {

            // Noll 2-21: tip/tilt (n=1) through 2nd coma/2nd trefoil/pentafoil (n=5).
            // 20 modes spanning 5 different radial orders, not just one odd + one even mode.
            ModeList modeList;
            for( int noll = 2; noll <= 21; ++noll ) modeList.push_back( ModeID(noll) );

            MomfbdJob job;
            TestRig rig( job, 64, modeList, 2.0 );    // realistic pupil sampling. A too-small pupil
                                            // gave spurious sign disagreement between
                                            // gradientVogel/gradientFiniteDifference at large
                                            // diversity, an undersampling artifact, not a real bug.

            // Distinct, nonzero, alternating-sign, modest magnitude (similar scale to the
            // original hand-picked {0.5,-0.3,0.4,-0.2}). No accidental symmetry between modes.
            vector<double> alphaTrue( modeList.size() );
            for( size_t i = 0; i < alphaTrue.size(); ++i ) {
                alphaTrue[i] = (i % 2 == 0 ? 1.0 : -1.0) * (0.3 + 0.02*i);
            }

            // Data is fixed once, at alphaTrue. refresh() only moves the trial alpha used
            // to build phi/PF/OTF. imgFT (the data) is untouched by it.
            rig.injectTruth( *rig.w, alphaTrue );
            rig.injectTruth( *rig.d, alphaTrue );

            auto refresh = [&]( const vector<double>& alpha ) {
                rig.setTrialAlpha( *rig.w, alpha );
                rig.setTrialAlpha( *rig.d, alpha );
                rig.resetAccumulators();
                rig.accumulate( *rig.w );
                rig.accumulate( *rig.d );
                rig.obj->calcHelpers();
            };

            SECTION( "At truth: gradient is ~0 for every mode, both parities" ) {
                refresh( alphaTrue );
                for( SubImage* im: { rig.w.get(), rig.d.get() } ) {
                    im->calcVogelWeight();
                    // gradientFiniteDifference is a forward difference. Exactly at a critical
                    // point the first-order term vanishes identically (metric is a sum of
                    // non-negative per-pixel terms that touches its floor of exactly 0 here,
                    // so the true gradient must be exactly 0, not just small), leaving fd's
                    // error dominated by the O(grad_step * curvature) second-order truncation term.
                    im->grad_step = 1e-9;
                    for( uint16_t m=0; m<rig.nModes; ++m ) {
                        double vg = im->gradientVogel(m);
                        double fd = im->gradientFiniteDifference(m);
                        CHECK( std::fabs(vg) < 1E-4 );
                        CHECK( std::fabs(fd) < 1E-4 );
                    }
                    im->grad_step = 1e-4;
                }
            }

            SECTION( "Away from truth: sign matches, and points back toward truth, per mode" ) {
                for( uint16_t m=0; m<rig.nModes; ++m ) {
                    for( double sgn: { -1.0, 1.0 } ) {
                        vector<double> alpha = alphaTrue;
                        alpha[m] += sgn*0.1;              // perturb only mode m
                        refresh( alpha );
                        double vgTotal = 0.0, fdTotal = 0.0;
                        for( SubImage* im: { rig.w.get(), rig.d.get() } ) {
                            im->calcVogelWeight();
                            double vg = im->gradientVogel(m);
                            // gradientFiniteDifference is a forward difference. For tip/tilt the
                            // *combined* W+D gradient is a small residual between two much larger,
                            // opposite-signed per-channel contributions (e.g. mode 0, sgn=-1:
                            // vg_W=+0.086, vg_D=-0.089, summing to only -0.0022). grad_step=1e-6
                            // leaves enough O(grad_step*curvature) truncation bias on each channel's
                            // own large fd value to swamp that small combined residual's sign.
                            im->grad_step = 1e-6;
                            double fd = im->gradientFiniteDifference(m);
                            im->grad_step = 1e-9;
                            double fdFine = im->gradientFiniteDifference(m);
                            im->grad_step = 1e-4;
                            CHECK( (vg>0) == (fd>0) );              // same sign, per channel
                            vgTotal += vg;
                            fdTotal += fdFine;
                        }
                        // "Points back toward truth" is only a property of the combined W+D
                        // gradient (both channels share this mode's alpha and are summed before
                        // use in the real solver's CG step.
                        // Individually, W and D can, and do, point opposite ways for tip/tilt here.
                        CHECK( (vgTotal>0) == (sgn>0) );
                        CHECK( (fdTotal>0) == (sgn>0) );
                    }
                }
            }

            SECTION( "FD converges toward Vogel's value as the step shrinks" ) {
                vector<double> alpha = alphaTrue;
                alpha[0] += 0.2;       // tip, away from truth
                alpha[2] += 0.2;       // defocus, away from truth
                refresh( alpha );
                for( SubImage* im: { rig.w.get(), rig.d.get() } ) {
                    im->calcVogelWeight();
                    for( uint16_t m: { (uint16_t)0, (uint16_t)2 } ) {
                        double vg = im->gradientVogel(m);
                        double step0 = im->grad_step;
                        im->grad_step = step0;
                        double fd0 = im->gradientFiniteDifference(m);
                        im->grad_step = step0/8;
                        double fd1 = im->gradientFiniteDifference(m);
                        im->grad_step = step0;
                        CHECK( std::fabs(fd1-vg) <= std::fabs(fd0-vg) + 1E-12 );
                    }
                }
            }


        }

    }

}
