#include "redux/momfbd/modes.hpp"


#include "redux/momfbd/util.hpp"

#include "redux/file/fileio.hpp"
#include "redux/image/fouriertransform.hpp"
#include "redux/image/utils.hpp"
#include "redux/image/zernike.hpp"
#include "redux/math/helpers.hpp"
#include "redux/util/cache.hpp"
#include "redux/translators.hpp"

#include <cmath>
#include <numeric>

#include <boost/filesystem.hpp>

using namespace redux::file;
using namespace redux::image;
using namespace redux::math;
using namespace redux::momfbd;
using namespace redux::util;
using namespace std;

namespace bfs = boost::filesystem;


ModeInfo::ModeInfo( const string& filename, uint16_t nPixels, bool norm )
    : firstMode(0), lastMode(0), modeNumber(0), nPupilPixels(nPixels),
      pupilRadius(0), angle(0), cutoff(0), filename(filename), normalize(norm) {

}


ModeInfo::ModeInfo(uint16_t modeNumber, uint16_t nPoints, double pupilRadius, double angle)
    : firstMode(0), lastMode(0), modeNumber(modeNumber), nPupilPixels(nPoints),
      pupilRadius(pupilRadius), angle(angle), cutoff(0), filename(""), normalize(true) {

}


ModeInfo::ModeInfo(uint16_t firstMode, uint16_t lastMode, uint16_t modeNumber, uint16_t nPoints, double pupilRadius, double angle, double cutoff)
    : firstMode(firstMode), lastMode(lastMode), modeNumber(modeNumber), nPupilPixels(nPoints),
      pupilRadius(pupilRadius), angle(angle), cutoff(cutoff), filename(""), normalize(true) {
          
}


ModeInfo::ModeInfo(uint16_t firstMode, uint16_t lastMode, const ModeList& modeList, uint16_t nPoints, double pupilRadius, double angle, double cutoff)
    : firstMode(firstMode), lastMode(lastMode), modeNumber(0), nPupilPixels(nPoints), modeList(modeList),
      pupilRadius(pupilRadius), angle(angle), cutoff(cutoff), filename(""), normalize(true) {
          
}

      
uint64_t ModeInfo::size( void ) const {
    static uint64_t sz = 4*sizeof(uint16_t) + 3*sizeof(double) + 2;
    sz += redux::util::size(modeList);
    sz += filename.length();
    return sz;
}


uint64_t ModeInfo::pack( char* ptr ) const {
    using redux::util::pack;
    uint64_t count = pack(ptr,firstMode);
    count += pack(ptr+count,lastMode);
    count += pack(ptr+count,modeNumber);
    count += pack(ptr+count,modeList);
    count += pack(ptr+count,nPupilPixels);
    count += pack(ptr+count,pupilRadius);
    count += pack(ptr+count,angle);
    count += pack(ptr+count,cutoff);
    count += pack(ptr+count,filename);
    count += pack(ptr+count,normalize);
    return count;
}


uint64_t ModeInfo::unpack( const char* ptr, bool swap_endian ) {
    using redux::util::unpack;
    uint64_t count = unpack(ptr,firstMode,swap_endian);
    count += unpack(ptr+count,lastMode,swap_endian);
    count += unpack(ptr+count,modeNumber,swap_endian);
    count += unpack(ptr+count,modeList,swap_endian);
    count += unpack(ptr+count,nPupilPixels,swap_endian);
    count += unpack(ptr+count,pupilRadius,swap_endian);
    count += unpack(ptr+count,angle,swap_endian);
    count += unpack(ptr+count,cutoff,swap_endian);
    count += unpack(ptr+count,filename,swap_endian);
    count += unpack(ptr+count,normalize);
    return count;
}


bool ModeInfo::operator<(const ModeInfo& rhs) const {
    if(filename != rhs.filename)
        return filename < rhs.filename;
    if(normalize != rhs.normalize)
        return !normalize;
    if(firstMode != rhs.firstMode)
        return firstMode < rhs.firstMode;
    if(lastMode != rhs.lastMode)
        return lastMode < rhs.lastMode;
    if(modeList != rhs.modeList)
        return modeList < rhs.modeList;
    if(modeNumber != rhs.modeNumber)
        return modeNumber < rhs.modeNumber;
    if(nPupilPixels != rhs.nPupilPixels)
        return nPupilPixels < rhs.nPupilPixels;
    if(pupilRadius != rhs.pupilRadius)
        return pupilRadius < rhs.pupilRadius;
    if(angle != rhs.angle)
        return angle < rhs.angle;
    return cutoff < rhs.cutoff;
}


ModeInfo::operator string() const {
    string ret = to_string(nPupilPixels)+":"+to_string(pupilRadius)+":";
    if( firstMode == lastMode ) {
        ret += "Z";
    } else {
        ret += "KL";
    }
    if( !modeList.empty() ) {
        redux::ModeListTranslator mlt;
        ret += "[" + mlt.put_value( modeList ).get() + "]";
    } else  {
        ret += "("+ to_string(modeNumber) + ")";
    }
    if( firstMode != lastMode ) {
        ret += ":(Z-basis=[" + to_string(firstMode) + "," +to_string(lastMode)+ "])";
    }
    if( !filename.empty() ) {
        ret += ":\"" + filename + "\"";
    }
    return ret;
}


PupilMode::PupilMode(uint16_t modeNumber, uint16_t nPoints, double r_c, double angle, int flags ) :
    Array<double> (nPoints, nPoints), atm_rms(0)  {      // Zernike

    if( modeNumber < 2 ) {
        Array<double>::operator=(modeNumber);
    } else {
        Zernike::getZernike( get(), nPoints, r_c, angle, modeNumber, flags );
    }

    atm_rms = sqrt(Zernike::getCovariance (modeNumber,modeNumber));


}


PupilMode::PupilMode(uint16_t firstZernike, uint16_t lastZernike, uint16_t klModeNumber,
                     uint16_t nPoints, double r_c, double angle, double cutoff, int flags ) :
    Array<double> (nPoints, nPoints), atm_rms(0) {

    if( firstZernike > lastZernike ) swap( firstZernike, lastZernike );

    if(klModeNumber < firstZernike || klModeNumber > lastZernike ) {
        throw invalid_argument("klModeNumber (" + to_string(klModeNumber) +
                               ") is not in the range [ firstMode (" + to_string( firstZernike ) +
                               "), lastMode (" + to_string( lastZernike ) + ")]");
    }

    zero();
    
        
    const Zernike::KLPtr& kle = Zernike::karhunenLoeveExpansion( firstZernike, lastZernike ).at(klModeNumber);

    ModeInfo z_info(0, 0, 0, nPoints, r_c, angle, cutoff);
    for(auto & weight : kle->zernikeWeights) {
        double c = weight.second;
        if(fabs(c) >= cutoff) {
            z_info.modeNumber = weight.first;
            auto& mode = redux::util::Cache::get< ModeInfo, PupilMode::Ptr >( z_info, PupilMode::Ptr() );
            if( !mode ) {
                mode.reset( new PupilMode( weight.first, nPoints, r_c, angle, flags ) );    // generate Zernike
            }
            this->add(*mode, c);
        }
    }
    
    if( flags&Zernike::NORMALIZE ) {     // numerical normalization
        size_t blockSize = nPoints*nPoints;
        long double normalization(0.0);
        redux::image::Pupil pupil = Pupil::fetch( nPoints, r_c );
        double* pupPtr = pupil.ptr();
        double* mPtr = ptr();
        for( size_t i(0); i<blockSize; ++i ) {
            if( pupPtr[i] > 0 ) {
                normalization += mPtr[i]*mPtr[i]*pupPtr[i];
            }
        }
        normalization = sqrtl( pupil.area/normalization );
        std::transform( mPtr, mPtr+blockSize, mPtr, std::bind(std::multiplies<long double>(), std::placeholders::_1, normalization));

    }
    atm_rms = sqrt(kle->covariance);

}


ModeSet::ModeSet() : info(""), J_T_xy{{0}}, J_xy_T{{0}}, tiltMode(-1,-1) {
    
}


ModeSet::ModeSet(ModeSet&& rhs) : redux::util::Array<double>(std::move(reinterpret_cast<redux::util::Array<double>&>(rhs))),
    info(std::move(rhs.info)), tiltMode(std::move(rhs.tiltMode)), modeList(std::move(rhs.modeList)),
    modePointers(std::move(rhs.modePointers)), atm_rms(std::move(rhs.atm_rms)) {
        
    memcpy( J_T_xy, rhs.J_T_xy, sizeof(J_T_xy) );
    memcpy( J_xy_T, rhs.J_xy_T, sizeof(J_xy_T) );

}


ModeSet::ModeSet(const ModeSet& rhs) : redux::util::Array<double>(reinterpret_cast<const redux::util::Array<double>&>(rhs)),
    info(rhs.info), tiltMode(rhs.tiltMode), modeList(rhs.modeList), modePointers(rhs.modePointers),
    atm_rms(rhs.atm_rms) {
        
    memcpy( J_T_xy, rhs.J_T_xy, sizeof(J_T_xy) );
    memcpy( J_xy_T, rhs.J_xy_T, sizeof(J_xy_T) );
    
}


uint64_t ModeSet::size( void ) const {
    uint64_t sz = Array<double>::size();
    sz += info.size() + tiltMode.size();
    sz += sizeof(J_T_xy) + sizeof(J_xy_T);
    sz += redux::util::size(modeList);
    sz += atm_rms.size()*sizeof(double) + sizeof(uint64_t);
    sz += norms.size()*sizeof(double) + sizeof(uint64_t);
    return sz;
}


uint64_t ModeSet::pack( char* data ) const {
    using redux::util::pack;
    uint64_t count = Array<double>::pack(data);
    count += info.pack(data+count);
    count += tiltMode.pack(data+count);
    count += pack(data+count,J_T_xy);
    count += pack(data+count,J_xy_T);
    count += pack(data+count,modeList);
    count += pack(data+count,atm_rms);
    count += pack(data+count,norms);
    return count;
}


uint64_t ModeSet::unpack( const char* data, bool swap_endian ) {
    using redux::util::unpack;
    uint64_t count = Array<double>::unpack(data,swap_endian);
    count += info.unpack(data+count,swap_endian);
    count += tiltMode.unpack(data+count,swap_endian);
    count += unpack(data+count,J_T_xy,swap_endian);
    count += unpack(data+count,J_xy_T,swap_endian);
    count += unpack(data+count,modeList,swap_endian);
    count += unpack(data+count,atm_rms,swap_endian);
    count += unpack(data+count,norms,swap_endian);
    modePointers.clear();
    if( nDimensions() == 2 ) {
        modePointers.push_back( ptr(0,0) );
    } else if ( nDimensions() == 3 ) {
        for( size_t i(0); i<dimSize(0); ++i ) {
            modePointers.push_back( ptr(i,0,0) );
        }
    }
    return count;
}


ModeSet& ModeSet::operator=( const ModeSet& rhs ) {
    redux::util::Array<double>::operator=( reinterpret_cast<const redux::util::Array<double>&>(rhs) );
    modeList = rhs.modeList;
    atm_rms = rhs.atm_rms;
    norms = rhs.norms;
    modePointers = rhs.modePointers;
    tiltMode = rhs.tiltMode;
    memcpy( J_T_xy, rhs.J_T_xy, sizeof(J_T_xy) );
    memcpy( J_xy_T, rhs.J_xy_T, sizeof(J_xy_T) );
    info = rhs.info;
    return *this;
}


ModeSet ModeSet::clone( void ) const {

    ModeSet tmp(*this);
    copy( reinterpret_cast<redux::util::Array<double>&>(tmp) );

    tmp.modePointers.clear();
    if( tmp.nDimensions() == 2 ) {
        tmp.modePointers.push_back( tmp.ptr(0,0) );
    } else {
        for(unsigned int i=0; i<tmp.dimSize(0); ++i) {
            tmp.modePointers.push_back( tmp.ptr(i,0,0) );
        }
    }

    return tmp;
    
}


bool ModeSet::load( const string& filename, uint16_t pixels ) {

    if ( bfs::is_regular_file(filename) ) {
        redux::file::readFile( filename, *this );
        if( (nDimensions() == 3) && (dimSize(1) == pixels) && (dimSize(2) == pixels) ) {          // matching modeset
            // TODO rescale file to right size
            info.nPupilPixels = pixels;
            info.pupilRadius = info.angle = 0;
            modeList.resize( dimSize(0) );
            uint16_t cnt(0);
            for( auto& m: modeList ) {
                m.type = MB_NONE;
                m.mode = cnt++;
            }
            modePointers.clear();
            for( unsigned int i=0; i<dimSize(0); ++i) {
                modePointers.push_back( ptr(i,0,0) );
            }
            return true;
        } else if( nDimensions() == 2 || dimSize(0) == pixels || dimSize(1) == pixels ) {   // matching single mode
            info.nPupilPixels = pixels;
            info.pupilRadius = info.angle = 0;
            modeList.resize( 1, ModeID( 0, MB_NONE ) );
            modePointers.resize( 1, ptr(0,0) );
            return true;
        } else {
            clear();
        }
    }

    return false;
    
}


void ModeSet::generate( uint16_t pixels, double radius, double angle, const ModeList& modes, int flags ) {
    
    resize();   // clear
    modeList = modes;
    modePointers.clear();

    if ( modes.empty() ) return;
    
    info.nPupilPixels = pixels;
    info.pupilRadius = radius;
    info.angle = angle;

    ModeInfo base_info(0, 0, 0, pixels, radius, angle, 0);
 
    resize( modeList.size(), pixels, pixels );
    
    Array<double> view( reinterpret_cast<const redux::util::Array<double>&>(*this), 0, 0, 0, pixels-1, 0, pixels-1 );
    set<Point16> forced;
    uint16_t n;
    int16_t m;
    for( auto& it : modeList ) {
        int tmp_flags = flags;
        ModeInfo minfo = base_info;
        minfo.modeNumber = it.mode;
        if( minfo.modeNumber == 2 || minfo.modeNumber == 3 || (it.type == ZERNIKE) ) {     // force use of Zernike modes for all tilts
            minfo.firstMode = minfo.lastMode = 0;
            if ( minfo.modeNumber == 2 ) tiltMode.x = modePointers.size();
            else if ( minfo.modeNumber == 3 ) tiltMode.y = modePointers.size();
            it.type = ZERNIKE;
        }
        Zernike::NollToNM( minfo.modeNumber, n, m );
        Point16 nm(n,abs(m));
        if( forced.count(nm) ) {  // already forced.
            tmp_flags &= ~Zernike::FORCE;
        } else {
            forced.insert(nm);
        }
        auto& mode = redux::util::Cache::get< ModeInfo, PupilMode::Ptr >( minfo );
        if( !mode || (tmp_flags&Zernike::FORCE) ) {
            mode.reset( new PupilMode( minfo.modeNumber, pixels, radius, angle, tmp_flags ) );    // Zernike
        }

        view.assign( reinterpret_cast<const redux::util::Array<double>&>(*mode) );
        modePointers.push_back(view.ptr(0,0,0));
        view.shift(0,1);
        atm_rms.push_back(mode->atm_rms);
    }

}


void ModeSet::generate( uint16_t pixels, double radius, double angle, uint16_t firstZernike, uint16_t lastZernike, const ModeList& modes, double cutoff, int flags ) {

    resize();       // clear
    modeList = modes;
    modePointers.clear();
    
    if ( modes.empty() ) return;
    
    info.nPupilPixels = pixels;
    info.pupilRadius = radius;
    info.angle = angle;
    
    ModeInfo base_info(firstZernike, lastZernike, 0, pixels, radius, angle, cutoff);
 
    resize( modeList.size(), pixels, pixels );
    
    Array<double> view( reinterpret_cast<const redux::util::Array<double>&>(*this), 0, 0, 0, pixels-1, 0, pixels-1 );
    
    for( auto& it : modeList ) {
        ModeInfo info = base_info;
        info.modeNumber = it.mode;
        if ( info.modeNumber == 2 || info.modeNumber == 3 || (it.type == ZERNIKE) ) {     // force use of Zernike modes for all tilts
            info.firstMode = info.lastMode = 0;
            it.type = ZERNIKE;
        }
        auto& mode = redux::util::Cache::get< ModeInfo, PupilMode::Ptr >( info );
        if( !mode || (flags&Zernike::FORCE) ) {
            if( it.type == ZERNIKE ) {     // force use of Zernike modes for all tilts
                mode.reset( new PupilMode( info.modeNumber, pixels, radius, angle, flags ) );    // Zernike
            } else {
                mode.reset( new PupilMode( firstZernike, lastZernike, info.modeNumber, pixels, radius, angle, cutoff, flags ) );    // K-L
            }
        }

        view.assign( reinterpret_cast<const redux::util::Array<double>&>(*mode) );
        modePointers.push_back(view.ptr(0,0,0));
        view.shift(0,1);
        atm_rms.push_back(mode->atm_rms);
    }
   
}


// Find the normalizations such that the integral of each mode over the pupil equals the pupil-area.
void ModeSet::getNorms( const redux::image::Pupil& pup ) {

    const double* pupPtr = pup.get();
    size_t nPixels = info.nPupilPixels*info.nPupilPixels;

    norms.resize(modePointers.size());
    for ( uint16_t i=0; i<modePointers.size(); ++i ) {
        double* ptr = modePointers[i];
        if( !ptr ) continue;
        double norm(0);
        for( size_t ind=0; ind<nPixels; ++ind) {
            if( pupPtr[ind] > 0 ) {
                double tmp = ptr[ind]*pupPtr[ind];
                norm += tmp*ptr[ind];               // i.e. = mode² * pupil
            }
        }
        norms[i] = sqrtl( norm/pup.area );

    }
}

namespace {

    // Build the diffraction PSF from phase = sign*delta*modePtr, using the same FFT convention
    // as SubImage::calcOTF's autocorrelate() path (PSF=|FT(PF)|^2).
    void computePSF( const double* modePtr, const redux::image::Pupil& pup, double delta, double sign, vector<double>& psfOut ) {
        size_t otfSize = 2*pup.nPixels;
        size_t otfSize2 = otfSize*otfSize;
        const double* pupPtr = pup.get();
        vector<redux::complex_t> PF( otfSize2, redux::complex_t(0) );
        for( const auto& ind: pup.pupilInOTF ) {
            PF[ind.second] = polar( pupPtr[ind.first], sign*delta*modePtr[ind.first] );
        }
        redux::image::FourierTransform ft( otfSize, otfSize, redux::image::FULLCOMPLEX );
        vector<redux::complex_t> ftOut( otfSize2 );
        ft.ft( PF.data(), ftOut.data(), redux::image::FULLCOMPLEX );
        psfOut.resize( otfSize2 );
        for( size_t i=0; i<otfSize2; ++i ) psfOut[i] = norm( ftOut[i] );
        redux::image::FourierTransform::reorder( psfOut.data(), otfSize, otfSize );
    }

    redux::util::PointD centroidOf( const double* img, size_t size ) {
        double sum(0), cx(0), cy(0);
        for( size_t y=0; y<size; ++y ) {
            for( size_t x=0; x<size; ++x ) {
                double v = img[y*size+x];
                sum += v;
                cx += v*x;
                cy += v*y;
            }
        }
        double half = (size-1)*0.5;
        return redux::util::PointD( cy/sum-half, cx/sum-half );   // ctor is (y,x)
    }

    // Empirically measure the subimage shift per unit alpha on the given mode,
    // by building the real PSF at +-delta and measuring the centroid of the result.
    // Assuming a hardcoded relationship between a phase-plane's slope and image shift
    // direction/magnitude has been fouond to be off by a factor ~2.
    redux::util::PointD measurePSFShift( const double* modePtr, const redux::image::Pupil& pup, double delta,
                                          uint16_t patchSize=0, const redux::util::Array<double>* window=nullptr ) {

        size_t otfSize = 2*pup.nPixels;
        vector<double> psfP, psfM;
        computePSF( modePtr, pup, delta,  1.0, psfP );
        computePSF( modePtr, pup, delta, -1.0, psfM );

        if( patchSize > 0 && patchSize < otfSize ) {
            vector<double> cropP( (size_t)patchSize*patchSize ), cropM( (size_t)patchSize*patchSize );
            size_t off = (otfSize-patchSize)/2;
            const double* winPtr = window ? window->get() : nullptr;
            for( size_t y=0; y<patchSize; ++y ) {
                for( size_t x=0; x<patchSize; ++x ) {
                    size_t srcIdx = (y+off)*otfSize + (x+off);
                    double w = winPtr ? winPtr[y*patchSize+x] : 1.0;
                    cropP[y*patchSize+x] = psfP[srcIdx]*w;
                    cropM[y*patchSize+x] = psfM[srcIdx]*w;
                }
            }
            redux::util::PointD cp = centroidOf( cropP.data(), patchSize );
            redux::util::PointD cm = centroidOf( cropM.data(), patchSize );
            return (cp - cm) * (1.0/(2.0*delta));
        }

        redux::util::PointD cp = centroidOf( psfP.data(), otfSize );
        redux::util::PointD cm = centroidOf( psfM.data(), otfSize );
        return (cp - cm) * (1.0/(2.0*delta));

    }

}


void ModeSet::measureJacobian( const redux::image::Pupil& pup, uint16_t patchSize, const redux::util::Array<double>* window ) {

    if( tiltMode.min() < 0 ) {

        fill_n( &J_T_xy[0][0], 4, 0.0 );
        fill_n( &J_xy_T[0][0], 4, 0.0 );

        size_t ySize = dimSize(1);
        size_t xSize = dimSize(2);
        vector<double> coeffs( 4, 0.0 );
        double* cdata = coeffs.data();
        const double* pupPtr = pup.get();
        map<vector<double>,uint16_t> fits;
        for( uint16_t i(0); i<modePointers.size(); ++i ) {
            double* ptr = modePointers[i];
            if( !ptr ) continue;
            fitPlane( ptr, ySize, xSize, pupPtr, cdata+1, cdata );
            fits[coeffs] = i;
        }
        if( fits.size() < 2 ) return;
        double chisq[3] = { numeric_limits<double>::max() };
        size_t cnt(0);
        for( const auto& m: fits ) {
            auto coeffs = m.first;
            chisq[cnt] = coeffs[0];
            if( cnt == 2 )  break;

            // Directly measure the actual PSF-shift produced by this candidate, rather
            // than relying on the geometric plane-fit slope. Delta is
            // chosen as a small fraction of the mode's own peak excursion, to stay in
            // the linear regime.
            const double* candPtr = modePointers[m.second];
            double peak(0);
            size_t nPix = (size_t)pup.nPixels*pup.nPixels;
            for( size_t i=0; i<nPix; ++i ) if( pupPtr[i] > 0 ) peak = std::max( peak, fabs(candPtr[i]) );
            double delta = (peak>0) ? (0.1/peak) : 1.0;
            redux::util::PointD resp = measurePSFShift( candPtr, pup, delta, patchSize, window );
            J_T_xy[0][cnt] = resp.x;
            J_T_xy[1][cnt] = resp.y;

            switch( cnt++ ) {
                case 0: tiltMode.x = m.second; break;   // We assume the first tilt is X, we swap below if the assumption is wrong.
                case 1: tiltMode.y = m.second; break;
                default: ;
            }
        }

        if( (100*chisq[0] < chisq[2]) && (100*chisq[1] < chisq[2]) ) {  // it seems we found 2 tilts.
            // Was the assumtion that the first found tilt is X accurate? Else swap tiltModes & columns in Jacobian
            if( fabs(J_T_xy[0][0])/fabs(J_T_xy[1][0]) < 1 ) {
                std::swap( tiltMode.x, tiltMode.y );
                std::swap( J_T_xy[0][0], J_T_xy[0][1] );
                std::swap( J_T_xy[1][0], J_T_xy[1][1] );
            }
        }
        invert_2x2( J_T_xy[0], J_xy_T[0] );
    }

}


void ModeSet::setPupilSize( uint16_t nPixels, double radiusInPixels , double rot ) {
    
    info.nPupilPixels = nPixels;
    info.pupilRadius = radiusInPixels;
    info.angle = rot;
        
}


void ModeSet::normalize( double scale ) {
    
    size_t nPixels = info.nPupilPixels*info.nPupilPixels;

    for ( uint16_t i=0; i<modePointers.size(); ++i ) {
        double* ptr = modePointers[i];
        double mode_scale = scale/norms[i];
        std::transform( ptr, ptr+nPixels, ptr, [mode_scale](const double& a) { return a*mode_scale; } );
        norms[i] = mode_scale;
    }
    
}
