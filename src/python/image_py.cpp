#include "redux/python/common.hpp"

#include <iostream>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>

#include <pybind11/complex.h>

#include "redux/image/fouriertransform.hpp"
#include "redux/image/pupil.hpp"
#include "redux/image/utils.hpp"
#include "redux/image/zernike.hpp"
#include "redux/momfbd/modes.hpp"
#include "redux/momfbd/util.hpp"


namespace redux {

    namespace python {

        namespace py = pybind11;
        using namespace redux::image;
        using namespace std;


        static py::tuple calculatePupilSize( double wavelength, uint32_t nPixels, double telescopeDiameter, double arcSecsPerPixel ) {
            double freqCutoff, pupilRadius;
            uint16_t nPupilPixels;
            Pupil::calculatePupilSize( freqCutoff, pupilRadius, nPupilPixels, wavelength, nPixels, telescopeDiameter, arcSecsPerPixel );
            return py::make_tuple( freqCutoff, pupilRadius, nPupilPixels );
        }


        static py::array_t<double> generatePupil( uint16_t pixels, double pupilRadius ) {
            Pupil p( pixels, pupilRadius );
            py::array_t<double> arr( vector<ssize_t>{ pixels, pixels } );
            std::copy( p.get(), p.get()+p.nElements(), arr.mutable_data() );
            return arr;
        }


        static py::tuple NollToNM( unsigned int j ) {
            uint16_t n; int16_t m;
            Zernike::NollToNM( j, n, m );
            return py::make_tuple( n, m );
        }


        static double calcCovariance( unsigned int i, unsigned int j ) {
            return Zernike::calcCovariance( i, j );
        }


        static py::array_t<double> getZernike( unsigned int nPixels, float radius, unsigned int nollIndex, float angle = 0.0f, bool normalize = true ) {
            py::array_t<double> arr( vector<ssize_t>{ (ssize_t)nPixels, (ssize_t)nPixels } );
            int flags = Zernike::GET_ZERNIKE | ( normalize ? Zernike::NORMALIZE : 0 );
            Zernike::getZernike( arr.mutable_data(), nPixels, radius, angle, nollIndex, flags );
            return arr;
        }


        static py::array_t<double> apodize( py::array_t<double, py::array::c_style | py::array::forcecast> input, size_t rowBlend, size_t colBlend, size_t rowMargin = 0, size_t colMargin = 0 ) {
            auto buf = input.request();
            if( buf.ndim != 2 ) throw invalid_argument( "apodize: input must be 2D" );
            size_t nRows = buf.shape[0], nCols = buf.shape[1];
            redux::util::Array<double> arr( nRows, nCols );
            std::copy( (double*)buf.ptr, (double*)buf.ptr+nRows*nCols, arr.get() );
            redux::image::apodizeInPlace( arr, rowBlend, colBlend, rowMargin, colMargin );
            py::array_t<double> out( vector<ssize_t>{ (ssize_t)nRows, (ssize_t)nCols } );
            std::copy( arr.get(), arr.get()+nRows*nCols, out.mutable_data() );
            return out;
        }


        static py::array_t<double> generateModeSet( uint16_t pixels, double radius, double angle, vector<uint16_t> modeNumbers, bool kl = true, uint16_t firstMode = 0, uint16_t lastMode = 0, double cutoff = 0.0, bool normalize = true ) {
            if( modeNumbers.empty() ) throw invalid_argument( "generate_modeset: modeNumbers must not be empty" );
            redux::momfbd::ModeList modes;
            for( auto mn: modeNumbers ) {
                modes.push_back( redux::momfbd::ModeID( mn, kl ? redux::momfbd::KARHUNEN_LOEVE : redux::momfbd::ZERNIKE ) );
            }
            redux::momfbd::ModeSet ms;
            int flags = normalize ? Zernike::NORMALIZE : 0;
            if( kl ) {
                uint16_t lm = lastMode ? lastMode : *max_element( modeNumbers.begin(), modeNumbers.end() );
                ms.generate( pixels, radius, angle, firstMode, lm, modes, cutoff, flags );
            } else {
                ms.generate( pixels, radius, angle, modes, flags );
            }
            size_t n = modeNumbers.size();
            py::array_t<double> out( vector<ssize_t>{ (ssize_t)n, (ssize_t)pixels, (ssize_t)pixels } );
            std::copy( ms.get(), ms.get()+ms.nElements(), out.mutable_data() );
            return out;
        }


        // DIAGNOSTIC: Use Object::initProcessing's modes->measureJacobian() call, for direct comparison against a
        // measured PSF.
        static py::dict measureJacobianPy( uint16_t pixels, double radius, double angle,
                vector<uint16_t> modeNumbers, double wavelength, double telescopeD, double arcSecPerPix,
                bool kl = false, uint16_t firstMode = 0, uint16_t lastMode = 0, double cutoff = 0.0,
                uint16_t patchSize = 0, int16_t apodizationSize = -1 ) {
            using namespace redux::momfbd;
            if( modeNumbers.empty() ) throw invalid_argument( "measure_jacobian: modeNumbers must not be empty" );
            ModeList modeList;
            for( auto mn: modeNumbers ) {
                modeList.push_back( ModeID( mn, kl ? KARHUNEN_LOEVE : ZERNIKE ) );
            }
            ModeSet ms;
            int flags = Zernike::NORMALIZE;
            if( kl ) {
                uint16_t lm = lastMode ? lastMode : *max_element( modeNumbers.begin(), modeNumbers.end() );
                ms.generate( pixels, radius, angle, firstMode, lm, modeList, cutoff, flags );
            } else {
                ms.generate( pixels, radius, angle, modeList, flags );
            }
            Pupil& pupil = Pupil::fetch( pixels, radius );
            ms.getNorms( pupil );
            ms.normalize();

            double freqCutoff, pupilRadius2;
            uint16_t nPupilPixels;
            Pupil::calculatePupilSize( freqCutoff, pupilRadius2, nPupilPixels, wavelength, pixels, telescopeD, arcSecPerPix );
            double scale = wavelength*(0.5*freqCutoff)/redux::momfbd::util::pix2cf( arcSecPerPix, telescopeD );

            ms.tiltMode = redux::util::PointI(-1,-1);
            if( patchSize > 0 ) {
                // Exactly mirrors Solver::init's window-construction (solver.cpp:112-126).
                redux::util::Array<double> window( patchSize, patchSize );
                window = 1.0;
                int16_t apodSize = (apodizationSize < 0) ? (patchSize/8) : apodizationSize;
                if( apodSize ) redux::image::apodizeInPlace( window, (size_t)apodSize );
                ms.measureJacobian( pupil, patchSize, &window );
            } else {
                ms.measureJacobian( pupil );   // bare (unwindowed, uncropped) calibration
            }

            py::dict out;
            out["tiltMode_x"] = ms.tiltMode.x;
            out["tiltMode_y"] = ms.tiltMode.y;
            auto a2s = ms.alphaToShift( redux::util::PointD(1,1) );
            auto s2a = ms.shiftToAlpha( redux::util::PointD(1,1) );
            out["alphaToShift"] = py::make_tuple( a2s.x, a2s.y );
            out["shiftToAlpha"] = py::make_tuple( s2a.x, s2a.y );
            out["freqCutoff"] = freqCutoff;
            out["scale"] = scale;
            out["J_T_xy"] = py::make_tuple( py::make_tuple( ms.J_T_xy[0][0], ms.J_T_xy[0][1] ),
                                            py::make_tuple( ms.J_T_xy[1][0], ms.J_T_xy[1][1] ) );

            // Also return the actual (post getNorms+normalize) mode arrays for the
            // tilt modes, exactly as stored in modePointers/used by addToPhi.
            size_t pupilSize2 = (size_t)pixels*pixels;
            if( ms.tiltMode.x >= 0 ) {
                py::array_t<double> mx( vector<ssize_t>{ (ssize_t)pixels, (ssize_t)pixels } );
                std::copy_n( ms.modePointers[ms.tiltMode.x], pupilSize2, mx.mutable_data() );
                out["tiltX_mode"] = mx;
            }
            if( ms.tiltMode.y >= 0 ) {
                py::array_t<double> my( vector<ssize_t>{ (ssize_t)pixels, (ssize_t)pixels } );
                std::copy_n( ms.modePointers[ms.tiltMode.y], pupilSize2, my.mutable_data() );
                out["tiltY_mode"] = my;
            }
            return out;
        }


        static py::array_t<double> psfFromPhase( uint16_t pupilPixels, double pupilRadius, py::array_t<double, py::array::c_style | py::array::forcecast> phase, bool normalizeSum = true ) {
            auto buf = phase.request();
            if( buf.ndim != 2 || (size_t)buf.shape[0] != pupilPixels || (size_t)buf.shape[1] != pupilPixels ) {
                throw invalid_argument( "psf_from_phase: phase must be pupilPixels x pupilPixels" );
            }
            Pupil pupil( pupilPixels, pupilRadius );
            size_t otfSize = 2*pupilPixels;
            vector<complex_t> PF( otfSize*otfSize, complex_t( 0, 0 ) );
            const double* pupPtr = pupil.get();
            const double* phiPtr = static_cast<double*>( buf.ptr );
            for( const auto& idx: pupil.pupilInOTF ) {
                size_t pi = idx.first, oi = idx.second;
                PF[oi] = std::polar( pupPtr[pi], phiPtr[pi] );
            }
            FourierTransform ft( otfSize, otfSize, FULLCOMPLEX );
            vector<complex_t> ftOut( otfSize*otfSize );
            ft.ft( PF.data(), ftOut.data(), FULLCOMPLEX );
            vector<double> psf( otfSize*otfSize );
            for( size_t i=0; i<psf.size(); ++i ) psf[i] = std::norm( ftOut[i] );
            FourierTransform::reorder( psf.data(), otfSize, otfSize );
            if( normalizeSum ) {
                double sum = 0;
                for( double v: psf ) sum += v;
                for( double& v: psf ) v /= sum;
            }
            py::array_t<double> out( vector<ssize_t>{ (ssize_t)otfSize, (ssize_t)otfSize } );
            std::copy( psf.begin(), psf.end(), out.mutable_data() );
            return out;
        }


        static py::array_t<double> convolve( py::array_t<double, py::array::c_style | py::array::forcecast> image, py::array_t<double, py::array::c_style | py::array::forcecast> kernel ) {
            auto ibuf = image.request();
            auto kbuf = kernel.request();
            if( ibuf.ndim != 2 || kbuf.ndim != 2 ) throw invalid_argument( "convolve: inputs must be 2D" );
            if( ibuf.shape[0] != kbuf.shape[0] || ibuf.shape[1] != kbuf.shape[1] ) {
                throw invalid_argument( "convolve: image and kernel must be the same size" );
            }
            size_t ny = ibuf.shape[0], nx = ibuf.shape[1];
            redux::util::Array<double> kArr( ny, nx );
            std::copy( (double*)kbuf.ptr, (double*)kbuf.ptr+ny*nx, kArr.get() );
            FourierTransform ft( kArr, REORDER_FT|NORMALIZE_FT );
            redux::util::Array<double> inArr( ny, nx ), outArr( ny, nx );
            std::copy( (double*)ibuf.ptr, (double*)ibuf.ptr+ny*nx, inArr.get() );
            ft.convolve( inArr.get(), outArr.get() );
            py::array_t<double> out( vector<ssize_t>{ (ssize_t)ny, (ssize_t)nx } );
            std::copy( outArr.get(), outArr.get()+ny*nx, out.mutable_data() );
            return out;
        }


        static py::array_t<complex_t> calcImgFt( uint16_t pupilPixels,
                py::array_t<double, py::array::c_style|py::array::forcecast> image ) {
            size_t otfSize = 2*pupilPixels, otfSize2 = otfSize*otfSize;
            auto buf = image.request();
            if( buf.ndim != 2 || (size_t)buf.shape[0] != otfSize || (size_t)buf.shape[1] != otfSize ) {
                throw invalid_argument( "calc_img_ft: image must be (2*pupilPixels) x (2*pupilPixels)" );
            }
            // same FourierTransform config + single-arg ft() call as SubImage::imgFT
            // uses in initialize().
            FourierTransform imgFT( otfSize, otfSize, REORDER_FT|FULLCOMPLEX );
            imgFT.ft( static_cast<double*>( buf.ptr ) );
            py::array_t<complex_t> out( vector<ssize_t>{ (ssize_t)otfSize, (ssize_t)otfSize } );
            std::copy( imgFT.get(), imgFT.get()+otfSize2, out.mutable_data() );
            return out;
        }


        // Inverse of calc_img_ft. Follows Object::restorePatch's avgObjFT.ift().
        static py::array_t<double> calcImgIft( uint16_t pupilPixels,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> imgft ) {
            size_t otfSize = 2*pupilPixels, otfSize2 = otfSize*otfSize;
            auto buf = imgft.request();
            if( buf.ndim != 2 || (size_t)buf.shape[0] != otfSize || (size_t)buf.shape[1] != otfSize ) {
                throw invalid_argument( "calc_img_ift: imgft must be (2*pupilPixels) x (2*pupilPixels)" );
            }
            FourierTransform ft( otfSize, otfSize, FULLCOMPLEX|REORDER_FT );
            std::copy( static_cast<complex_t*>(buf.ptr), static_cast<complex_t*>(buf.ptr)+otfSize2, ft.get() );
            py::array_t<double> out( vector<ssize_t>{ (ssize_t)otfSize, (ssize_t)otfSize } );
            ft.ift( out.mutable_data() );
            return out;
        }


        // DIAGNOSTIC: Use SubImage::calcPFOTF, so normalization is identical to the real code.
        static py::tuple calcPfOtfMaster( uint16_t pupilPixels, double pupilRadius,
                py::array_t<double, py::array::c_style|py::array::forcecast> phi,
                double otfNormalization ) {
            size_t otfSize = 2*pupilPixels;
            size_t otfSize2 = otfSize*otfSize;
            size_t pupilSize2 = (size_t)pupilPixels*pupilPixels;

            auto buf = phi.request();
            if( buf.ndim != 2 || (size_t)buf.shape[0] != pupilPixels || (size_t)buf.shape[1] != pupilPixels ) {
                throw invalid_argument( "calc_pf_otf_master: phi must be pupilPixels x pupilPixels" );
            }
            const double* phiPtr = static_cast<const double*>( buf.ptr );

            Pupil& pupil = Pupil::fetch( pupilPixels, pupilRadius );
            const double* pupilPtr = pupil.get();

            vector<complex_t> PF( pupilSize2, complex_t(0) );
            vector<complex_t> OTF( otfSize2, complex_t(0) );
            for( const auto& ind: pupil.pupilInOTF ) {
                PF[ind.first] = std::polar( pupilPtr[ind.first], phiPtr[ind.first] );
                OTF[ind.second] = otfNormalization*PF[ind.first];
            }

            FourierTransform otfFT( otfSize, otfSize, REORDER_IMG|REORDER_FT|FULLCOMPLEX|NORMALIZE_FT );
            otfFT.setCentered();
            otfFT.autocorrelate( OTF.data(), OTF.data(), true );

            py::array_t<complex_t> pfOut( vector<ssize_t>{ (ssize_t)pupilPixels, (ssize_t)pupilPixels } );
            std::copy( PF.begin(), PF.end(), pfOut.mutable_data() );
            py::array_t<complex_t> otfOut( vector<ssize_t>{ (ssize_t)otfSize, (ssize_t)otfSize } );
            std::copy( OTF.begin(), OTF.end(), otfOut.mutable_data() );
            return py::make_tuple( pfOut, otfOut );
        }


        // DIAGNOSTIC: Use SubImage::metricChange to evaluate the gradient.
        static double calcMetricChangeMaster( uint16_t pupilPixels, double pupilRadius,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> otf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> newOtf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> ft,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> P,
                py::array_t<double, py::array::c_style|py::array::forcecast> Q ) {

            size_t otfSize = 2*pupilPixels;
            size_t otfSize2 = otfSize*otfSize;

            Pupil& pupil = Pupil::fetch( pupilPixels, pupilRadius );

            const complex_t* oldOTF = static_cast<const complex_t*>( otf.request().ptr );
            const complex_t* newOTF = static_cast<const complex_t*>( newOtf.request().ptr );
            const complex_t* ftPtr  = static_cast<const complex_t*>( ft.request().ptr );
            const complex_t* p      = static_cast<const complex_t*>( P.request().ptr );
            const double* q         = static_cast<const double*>( Q.request().ptr );

            complex_t dp, dsj;
            double dl(0.0);
            for( const size_t& ind: pupil.otfSupport ) {
                dsj = newOTF[ind] - oldOTF[ind];
                dp = conj(ftPtr[ind]) * dsj;
                double dq = 2.0 * (oldOTF[ind].real()*dsj.real() + oldOTF[ind].imag()*dsj.imag()) + norm(dsj);
                double dn = 2.0 * (dp.real()*p[ind].real() + dp.imag()*p[ind].imag()) + norm(dp);
                dl -= (q[ind]*dn - dq*(norm(p[ind]))) / (q[ind]*(q[ind]+dq));
            }
            return dl / otfSize2;
        }


        // DIAGNOSTIC: Use SubImage::calcPFOTF to evaluate the generated PF/OTF.
        static py::tuple calcPfOtfFixed( uint16_t pupilPixels, double pupilRadius,
                py::array_t<double, py::array::c_style|py::array::forcecast> phi,
                double otfNormalization ) {
            size_t otfSize = 2*pupilPixels;
            size_t otfSize2 = otfSize*otfSize;
            size_t pupilSize2 = (size_t)pupilPixels*pupilPixels;

            auto buf = phi.request();
            if( buf.ndim != 2 || (size_t)buf.shape[0] != pupilPixels || (size_t)buf.shape[1] != pupilPixels ) {
                throw invalid_argument( "calc_pf_otf_fixed: phi must be pupilPixels x pupilPixels" );
            }
            const double* phiPtr = static_cast<const double*>( buf.ptr );

            Pupil& pupil = Pupil::fetch( pupilPixels, pupilRadius );
            const double* pupilPtr = pupil.get();

            vector<complex_t> PF( pupilSize2, complex_t(0) );
            vector<complex_t> OTF( otfSize2, complex_t(0) );
            for( const auto& ind: pupil.pupilInOTF ) {
                PF[ind.first] = std::polar( pupilPtr[ind.first], phiPtr[ind.first] );
                OTF[ind.second] = otfNormalization*PF[ind.first];
            }

            FourierTransform tmpOTF( otfSize, otfSize, FULLCOMPLEX );
            vector<complex_t> pfFT( otfSize2 );
            tmpOTF.ft( OTF.data(), pfFT.data(), FULLCOMPLEX );
            vector<complex_t> psf( otfSize2 );
            std::transform( pfFT.begin(), pfFT.end(), psf.begin(), []( const complex_t& a ) { return complex_t(std::norm(a)); } );
            tmpOTF.ft( psf.data(), OTF.data(), NORMALIZE_FT|FULLCOMPLEX );
            FourierTransform::reorder( OTF.data(), otfSize, otfSize );

            vector<complex_t> H( otfSize2 );
            tmpOTF.zero();
            FourierTransform::reorderInto( PF.data(), pupilPixels, pupilPixels, tmpOTF.get(), otfSize, otfSize );
            tmpOTF.ift( H.data() );

            py::array_t<complex_t> pfOut( vector<ssize_t>{ (ssize_t)pupilPixels, (ssize_t)pupilPixels } );
            std::copy( PF.begin(), PF.end(), pfOut.mutable_data() );
            py::array_t<complex_t> otfOut( vector<ssize_t>{ (ssize_t)otfSize, (ssize_t)otfSize } );
            std::copy( OTF.begin(), OTF.end(), otfOut.mutable_data() );
            py::array_t<complex_t> hOut( vector<ssize_t>{ (ssize_t)otfSize, (ssize_t)otfSize } );
            std::copy( H.begin(), H.end(), hOut.mutable_data() );
            return py::make_tuple( pfOut, otfOut, hOut );
        }


        static py::array_t<double> calcVogelWeightMaster( uint16_t pupilPixels, double pupilRadius,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> otf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> imgft,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> pf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> pq,
                py::array_t<double, py::array::c_style|py::array::forcecast> ps,
                py::array_t<double, py::array::c_style|py::array::forcecast> qs ) {

            size_t otfSize = 2*pupilPixels;
            size_t otfSize2 = otfSize*otfSize;
            size_t pupilSize2 = (size_t)pupilPixels*pupilPixels;

            Pupil& pupil = Pupil::fetch( pupilPixels, pupilRadius );
            const double* pupilPtr = pupil.get();

            const complex_t* otfPtr = static_cast<const complex_t*>( otf.request().ptr );
            const complex_t* ftPtr  = static_cast<const complex_t*>( imgft.request().ptr );
            const complex_t* pfPtr  = static_cast<const complex_t*>( pf.request().ptr );
            const complex_t* pqPtr  = static_cast<const complex_t*>( pq.request().ptr );
            const double* psPtr     = static_cast<const double*>( ps.request().ptr );
            const double* qsPtr     = static_cast<const double*>( qs.request().ptr );

            auto normOf = []( const complex_t* p, size_t n ) {
                double s = 0.0;
                for( size_t i=0; i<n; ++i ) s += std::norm(p[i]);
                return s;
            };

            FourierTransform tmpOTF( otfSize, otfSize, FULLCOMPLEX );
            complex_t* tmpOtfPtr = tmpOTF.get();
            vector<complex_t> glVec( otfSize2 ), hjVec( otfSize2 );
            complex_t* glPtr = glVec.data();
            complex_t* hjPtr = hjVec.data();

            tmpOTF.zero();
            FourierTransform::reorderInto( pfPtr, pupilPixels, pupilPixels, tmpOtfPtr, otfSize, otfSize );
            double n_embed_pf = normOf(tmpOtfPtr, otfSize2);
            tmpOTF.ift( hjPtr );
            double n_hj = normOf(hjPtr, otfSize2);
            std::cerr << "[vogdbg] sum|embed_pf|^2=" << n_embed_pf << "  sum|hj|^2=" << n_hj
                       << "  ratio(hj/embed_pf)=" << (n_hj/n_embed_pf) << "  otfSize2=" << otfSize2 << std::endl;

            tmpOTF.zero();
            for( const size_t& ind: pupil.otfSupport ) {
                tmpOtfPtr[ind] = (pqPtr[ind]*ftPtr[ind] - psPtr[ind]*otfPtr[ind]) / qsPtr[ind];
            }
            double n_R = normOf(tmpOtfPtr, otfSize2);

            FourierTransform::reorder( tmpOtfPtr, otfSize, otfSize );
            tmpOTF.ift( glPtr );
            double n_gl = normOf(glPtr, otfSize2);
            std::cerr << "[vogdbg] sum|R|^2=" << n_R << "  sum|gl|^2=" << n_gl
                       << "  ratio(gl/R)=" << (n_gl/n_R) << std::endl;

            std::transform( glPtr, glPtr+otfSize2, hjPtr, glPtr,
                      []( const complex_t& g, const complex_t& h ) {
                          return h * g.real();
                      });
            double n_Z = normOf(glPtr, otfSize2);

            tmpOTF.ft( glPtr );
            double n_FZ = normOf(tmpOtfPtr, otfSize2);
            std::cerr << "[vogdbg] sum|Z|^2=" << n_Z << "  sum|FZ|^2=" << n_FZ
                       << "  ratio(FZ/Z)=" << (n_FZ/n_Z) << std::endl;

            FourierTransform::reorder( tmpOtfPtr, otfSize, otfSize );

            vector<double> vogel( pupilSize2, 0.0 );
            for( auto& ind: pupil.pupilInOTF ) {
                vogel[ind.first] = imag( conj(pfPtr[ind.first]) * tmpOtfPtr[ind.second] ) * pupilPtr[ind.first];
            }

            py::array_t<double> out( vector<ssize_t>{ (ssize_t)pupilPixels, (ssize_t)pupilPixels } );
            std::copy( vogel.begin(), vogel.end(), out.mutable_data() );
            return out;
        }


        static py::array_t<double> calcVogelWeightTruth( uint16_t pupilPixels, double pupilRadius,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> otf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> imgft,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> pf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> pq,
                py::array_t<double, py::array::c_style|py::array::forcecast> ps,
                py::array_t<double, py::array::c_style|py::array::forcecast> qs ) {

            size_t otfSize = 2*pupilPixels;
            size_t otfSize2 = otfSize*otfSize;
            size_t pupilSize2 = (size_t)pupilPixels*pupilPixels;

            Pupil& pupil = Pupil::fetch( pupilPixels, pupilRadius );
            const double* pupilPtr = pupil.get();

            const complex_t* otfPtr = static_cast<const complex_t*>( otf.request().ptr );
            const complex_t* ftPtr  = static_cast<const complex_t*>( imgft.request().ptr );
            const complex_t* pfPtr  = static_cast<const complex_t*>( pf.request().ptr );
            const complex_t* pqPtr  = static_cast<const complex_t*>( pq.request().ptr );
            const double* psPtr     = static_cast<const double*>( ps.request().ptr );
            const double* qsPtr     = static_cast<const double*>( qs.request().ptr );

            FourierTransform tmpOTF( otfSize, otfSize, FULLCOMPLEX );
            vector<complex_t> hVec( otfSize2 );
            complex_t* H = hVec.data();
            tmpOTF.zero();
            FourierTransform::reorderInto( pfPtr, pupilPixels, pupilPixels, tmpOTF.get(), otfSize, otfSize );
            tmpOTF.ift( H );

            vector<complex_t> R( otfSize2, complex_t(0) );
            for( const size_t& ind: pupil.otfSupport ) {
                R[ind] = ( std::conj(otfPtr[ind])*psPtr[ind] - std::conj(ftPtr[ind])*pqPtr[ind] ) / qsPtr[ind];
            }

            FourierTransform ft( otfSize, otfSize, FULLCOMPLEX );
            vector<complex_t> Z( otfSize2 );
            ft.ft( R.data(), Z.data(), FULLCOMPLEX );
            for( size_t ind=0; ind<otfSize2; ++ind ) {
                Z[ind] = Z[ind].real() * std::conj(H[ind]);
            }

            vector<complex_t> FZ( otfSize2 );
            ft.ft( Z.data(), FZ.data(), FULLCOMPLEX );

            vector<double> vogel( pupilSize2, 0.0 );
            for( auto& ind: pupil.pupilInOTF ) {
                vogel[ind.first] = -imag( pfPtr[ind.first] * FZ[ind.second] ) * pupilPtr[ind.first];
            }

            py::array_t<double> out( vector<ssize_t>{ (ssize_t)pupilPixels, (ssize_t)pupilPixels } );
            std::copy( vogel.begin(), vogel.end(), out.mutable_data() );
            return out;
        }


        static py::array_t<double> calcVogelWeight( uint16_t pupilPixels, double pupilRadius,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> otf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> imgft,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> pf,
                py::array_t<complex_t, py::array::c_style|py::array::forcecast> pq,
                py::array_t<double, py::array::c_style|py::array::forcecast> ps,
                py::array_t<double, py::array::c_style|py::array::forcecast> qs ) {

            size_t otfSize = 2*pupilPixels;
            size_t otfSize2 = otfSize*otfSize;
            size_t pupilSize2 = (size_t)pupilPixels*pupilPixels;

            Pupil& pupil = Pupil::fetch( pupilPixels, pupilRadius );

            const complex_t* otfPtr = static_cast<const complex_t*>( otf.request().ptr );
            const complex_t* ftPtr  = static_cast<const complex_t*>( imgft.request().ptr );
            const complex_t* pfPtr  = static_cast<const complex_t*>( pf.request().ptr );
            const complex_t* pqPtr  = static_cast<const complex_t*>( pq.request().ptr );
            const double* psPtr     = static_cast<const double*>( ps.request().ptr );
            const double* qsPtr     = static_cast<const double*>( qs.request().ptr );

            FourierTransform tmpOTF( otfSize, otfSize, FULLCOMPLEX );
            complex_t* tmpOtfPtr = tmpOTF.get();
            vector<complex_t> glVec( otfSize2 ), hjVec( otfSize2 );
            complex_t* glPtr = glVec.data();
            complex_t* hjPtr = hjVec.data();

            tmpOTF.zero();
            FourierTransform::reorderInto( pfPtr, pupilPixels, pupilPixels, tmpOtfPtr, otfSize, otfSize );
            tmpOTF.ift( hjPtr );
            {
                complex_t* tmpBuf = glPtr;
                std::copy_n( hjPtr, otfSize2, tmpBuf );
                for( size_t y=0; y<otfSize; ++y ) {
                    size_t ry = (otfSize-y)%otfSize;
                    for( size_t x=0; x<otfSize; ++x ) {
                        size_t rx = (otfSize-x)%otfSize;
                        hjPtr[y*otfSize+x] = tmpBuf[ry*otfSize+rx] * double(otfSize2);
                    }
                }
            }

            tmpOTF.zero();
            for( const size_t& ind: pupil.otfSupport ) {
                tmpOtfPtr[ind] = ( std::conj(pqPtr[ind])*ftPtr[ind] - psPtr[ind]*std::conj(otfPtr[ind]) ) / qsPtr[ind];
            }

            FourierTransform::reorder( tmpOtfPtr, otfSize, otfSize );
            tmpOTF.ift( glPtr );

            std::transform( glPtr, glPtr+otfSize2, hjPtr, glPtr,
                      []( const complex_t& g, const complex_t& h ) {
                          return h * g.real();
                      });

            tmpOTF.ft( glPtr );
            {
                complex_t* tmpBuf = hjPtr;
                std::copy_n( tmpOtfPtr, otfSize2, tmpBuf );
                for( size_t y=0; y<otfSize; ++y ) {
                    size_t ry = (otfSize-y)%otfSize;
                    for( size_t x=0; x<otfSize; ++x ) {
                        size_t rx = (otfSize-x)%otfSize;
                        tmpOtfPtr[y*otfSize+x] = tmpBuf[ry*otfSize+rx] / double(otfSize2);
                    }
                }
            }
            FourierTransform::reorder( tmpOtfPtr, otfSize, otfSize );

            vector<double> vogel( pupilSize2, 0.0 );
            for( auto& ind: pupil.pupilInOTF ) {
                vogel[ind.first] = imag( conj(pfPtr[ind.first]) * tmpOtfPtr[ind.second] );
            }

            py::array_t<double> out( vector<ssize_t>{ (ssize_t)pupilPixels, (ssize_t)pupilPixels } );
            std::copy( vogel.begin(), vogel.end(), out.mutable_data() );
            return out;
        }


        static py::dict karhunenLoeveExpansion( uint16_t firstMode, uint16_t lastMode ) {
            const auto& kle = Zernike::karhunenLoeveExpansion( firstMode, lastMode );
            py::dict result;
            for( const auto& entry: kle ) {
                py::list weights;
                for( const auto& w: entry.second->zernikeWeights ) {
                    weights.append( py::make_tuple( w.first, w.second ) );
                }
                result[py::int_( entry.first )] = py::make_tuple( entry.second->covariance, weights );
            }
            return result;
        }


        void init_image( py::module_& m ) {
            m.def( "calculate_pupil_size", &calculatePupilSize,
                   "(freqCutoff, pupilRadiusInPixels, nPupilPixels) for the given optical setup.",
                   py::arg( "wavelength" ), py::arg( "nPixels" ), py::arg( "telescopeDiameter" ), py::arg( "arcSecsPerPixel" ) );

            m.def( "generatePupil", &generatePupil,
                   "A circular pupil amplitude array (pixels x pixels), via redux's Pupil class.",
                   py::arg( "pixels" ), py::arg( "pupilRadius" ) );

            m.def( "zernike_noll_to_nm", &NollToNM,
                   "Noll index -> (radial order n, azimuthal order m).", py::arg( "nollIndex" ) );

            m.def( "zernike_covariance", &calcCovariance,
                   "Noll cross-covariance of two Zernike modes (Kolmogorov statistics, D/r0=1).",
                   py::arg( "nollIndex1" ), py::arg( "nollIndex2" ) );

            m.def( "zernike_mode", &getZernike,
                   "A single normalized Zernike mode image (pixels x pixels).",
                   py::arg( "nPixels" ), py::arg( "radius" ), py::arg( "nollIndex" ),
                   py::arg( "angle" ) = 0.0f, py::arg( "normalize" ) = true );

            m.def( "kl_expansion", &karhunenLoeveExpansion,
                   "Karhunen-Loeve basis over [firstMode, lastMode]: {noll_index: (covariance, [(noll_index, weight), ...])}.",
                   py::arg( "firstMode" ), py::arg( "lastMode" ) );

            m.def( "apodize", &apodize,
                   "Raised-cosine edge taper (same as redux::image::apodizeInPlace applies to real channel images).",
                   py::arg( "input" ), py::arg( "rowBlend" ), py::arg( "colBlend" ),
                   py::arg( "rowMargin" ) = 0, py::arg( "colMargin" ) = 0 );

            m.def( "generate_modeset", &generateModeSet,
                   "A complete mode basis (nModes x pixels x pixels), via redux's own ModeSet::generate().",
                   py::arg( "pixels" ), py::arg( "radius" ), py::arg( "angle" ), py::arg( "modeNumbers" ),
                   py::arg( "kl" ) = true, py::arg( "firstMode" ) = 0, py::arg( "lastMode" ) = 0,
                   py::arg( "cutoff" ) = 0.0, py::arg( "normalize" ) = true );

            m.def( "measure_jacobian", &measureJacobianPy,
                   "DIAGNOSTIC: exact transcription of Object::initProcessing's "
                   "modes->measureJacobian() call.",
                   py::arg( "pixels" ), py::arg( "radius" ), py::arg( "angle" ), py::arg( "modeNumbers" ),
                   py::arg( "wavelength" ), py::arg( "telescopeD" ), py::arg( "arcSecPerPix" ),
                   py::arg( "kl" ) = false, py::arg( "firstMode" ) = 0, py::arg( "lastMode" ) = 0,
                   py::arg( "cutoff" ) = 0.0, py::arg( "patchSize" ) = 0, py::arg( "apodizationSize" ) = -1 );

            m.def( "psf_from_phase", &psfFromPhase,
                   "PSF (sum-normalized by default) from a phase map over the pupil, using redux's exact "
                   "embedding/FFT convention (ported from the validated gen_synthetic_psf.cpp).",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "phase" ), py::arg( "normalizeSum" ) = true );

            m.def( "convolve", &convolve,
                   "FFT-based convolution of two same-size arrays, via redux's own FourierTransform::convolve().",
                   py::arg( "image" ), py::arg( "kernel" ) );

            m.def( "calc_img_ft", &calcImgFt,
                   "imgFT from a raw (2*pupilPixels)x(2*pupilPixels) image, via the exact "
                   "FourierTransform config + ft() call SubImage::initialize() uses.",
                   py::arg( "pupilPixels" ), py::arg( "image" ) );

            m.def( "calc_img_ift", &calcImgIft,
                   "Inverse of calc_img_ft. exact mirror of Object::restorePatch's avgObjFT.ift() call.",
                   py::arg( "pupilPixels" ), py::arg( "imgft" ) );

            m.def( "calc_pf_otf_master", &calcPfOtfMaster,
                   "DIAGNOSTIC: exact transcription of master's current SubImage::calcPFOTF.",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "phi" ),
                   py::arg( "otfNormalization" ) = 1.0 );

            m.def( "calc_metric_change_master", &calcMetricChangeMaster,
                   "DIAGNOSTIC: exact transcription of SubImage::metricChange.",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "otf" ),
                   py::arg( "newOtf" ), py::arg( "ft" ), py::arg( "P" ), py::arg( "Q" ) );

            m.def( "calc_pf_otf_fixed", &calcPfOtfFixed,
                   "DIAGNOSTIC: exact transcription of the fixed SubImage::calcPFOTF (returns pf, otf, H).",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "phi" ),
                   py::arg( "otfNormalization" ) = 1.0 );

            m.def( "calc_vogel_weight_master", &calcVogelWeightMaster,
                   "DIAGNOSTIC: exact transcription of master's current SubImage::calcVogelWeight.",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "otf" ), py::arg( "imgft" ),
                   py::arg( "pf" ), py::arg( "pq" ), py::arg( "ps" ), py::arg( "qs" ) );

            m.def( "calc_vogel_weight_truth", &calcVogelWeightTruth,
                   "DIAGNOSTIC: the formula validated against Vogel (1998) Appendix B yesterday.",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "otf" ), py::arg( "imgft" ),
                   py::arg( "pf" ), py::arg( "pq" ), py::arg( "ps" ), py::arg( "qs" ) );

            m.def( "calc_vogel_weight", &calcVogelWeight,
                   "Exact transcription of the CURRENT SubImage::calcVogelWeight (kept in sync, "
                   "unlike calc_vogel_weight_master/_truth which are frozen historical snapshots).",
                   py::arg( "pupilPixels" ), py::arg( "pupilRadius" ), py::arg( "otf" ), py::arg( "imgft" ),
                   py::arg( "pf" ), py::arg( "pq" ), py::arg( "ps" ), py::arg( "qs" ) );
        }

    }  // namespace python

}  // namespace redux
