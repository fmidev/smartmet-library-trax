%define DIRNAME trax
%define LIBNAME smartmet-%{DIRNAME}
%define SPECNAME smartmet-library-%{DIRNAME}

# https://fedoraproject.org/wiki/Changes/Broken_RPATH_will_fail_rpmbuild
%global __brp_check_rpaths %{nil}

%if 0%{?rhel} && 0%{rhel} < 9
%define smartmet_boost boost169
%else
%define smartmet_boost boost
%endif

%define smartmet_fmt_min 12.0.0
%define smartmet_fmt_max 13.0.0
%define smartmet_fmt fmt-libs >= %{smartmet_fmt_min}, fmt-libs < %{smartmet_fmt_max}
%define smartmet_fmt_devel fmt-devel >= %{smartmet_fmt_min}, fmt-devel < %{smartmet_fmt_max}

Summary: Trax library
Name: %{SPECNAME}
Version: 26.12.23
Release: 1%{?dist}.fmi
License: MIT
Group: Development/Libraries
URL: https://github.com/fmidev/smartmet-library-trax
Source0: %{name}.tar.gz
BuildRoot: %{_tmppath}/%{name}-%{version}-%{release}-buildroot-%(%{__id_u} -n)
BuildRequires: %{smartmet_boost}-devel
BuildRequires: gcc-c++
BuildRequires: smartmet-library-macgyver-devel >= 26.12.3-3
BuildRequires: make
BuildRequires: rpm-build
BuildRequires: gdal312-devel
BuildRequires: geos313-devel
BuildRequires: %{smartmet_fmt_devel}
BuildRequires: libcurl-devel >= 7.68.0
Requires: smartmet-library-macgyver >= 26.12.3-3
Requires: gdal312
Requires: geos313
Requires: %{smartmet_fmt}
Requires: libcurl >= 7.68.0
Provides: %{LIBNAME}
#TestRequires: %{smartmet_boost}-devel
#TestRequires: gcc-c++
#TestRequires: make
#TestRequires: fmt-devel
#TestRequires: geos313-devel
#TestRequires: gdal312-devel
#TestRequires: smartmet-library-macgyver-devel >= 26.12.3-3
%description
Isoline/isoband calculation library.

%prep
rm -rf $RPM_BUILD_ROOT

%setup -q -n %{SPECNAME}

%build
make %{_smp_mflags}

%install
%makeinstall

%clean
rm -rf $RPM_BUILD_ROOT

%files
%defattr(0775,root,root,0775)
%{_libdir}/lib%{LIBNAME}.so

%package -n %{SPECNAME}-devel
Summary: Isoband/isoline calculation development files
Provides: %{SPECNAME}-devel
Requires: %{SPECNAME} = %{version}-%{release}
Requires: smartmet-library-macgyver-devel >= 26.12.3-3
Requires: gdal312-devel
Requires: geos313-devel
BuildRequires: %{smartmet_boost}-devel
BuildRequires: gcc-c++
%if %{defined el7}
BuildRequires: devtoolset-7-gcc-c++
#TestRequires: devtoolset-7-gcc-c++
%endif
BuildRequires: make
BuildRequires: rpm-build

%description -n %{SPECNAME}-devel
Trax isoline/isoband calculation library development files

%files -n %{SPECNAME}-devel
%defattr(0664,root,root,0775)
%{_includedir}/smartmet/%{DIRNAME}

%changelog
* Wed Dec 23 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.23-1.fmi
- Faster contouring when much of the data is outside the contour levels, such as dry areas of precipitation: runs of cells below, between or above the isolines and isobands are skipped

* Mon Dec 21 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.21-1.fmi
- Fixed the RHEL 8 build: the packed isoband shell R-tree used a lambda, which GCC 8 cannot copy-assign

* Fri Dec 18 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.18-2.fmi
- Accelerate isolines and isobands, reduce joint storage and support bulk grid rows
- Fix subdivision, row matching and strict ring traversal at shared vertices

* Fri Dec 18 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.18-1.fmi
- Fixed isobands of grids with a row collapsed into a point, such as a pole of global data in a polar map: an isoband reaching the point in several sectors was not a valid polygon, since its ring passed through the point several times via different vertices
- Savitzky-Golay smoothing wraps grids periodic in x, such as global data, around like the other smoothing methods do, instead of mirroring them at the edges. Added an overload of savitzky_golay() with the period

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-3.fmi
- Fixed gaps between isobands in saddle cells with three levels, corners at the lower limit next to missing corners, duplicate isovalues and limits, isobands containing later isobands, logarithmic interpolation of values without a logarithm

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-2.fmi
- Wait for all threads before reporting a contouring failure
- Do not raise the upper limit of a closed range twice when contouring with threads
- Rebuilt to include the ThreadPool, WorkQueue and WorkerPool fixes of macgyver 26.12.3-3

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-1.fmi
- Repackaged due to the ABI change of the date library in macgyver

* Wed Dec 2 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.2-1.fmi
- Fixed a stack buffer overflow with subdivide(10) in saddle cells with three levels
- Fixed desliver reading before the first vertex after a spike at the start
- The level search is reset when a Contour object is reused

* Fri Nov 27 2026 Andris Pavēnis <andris.pavenis@fmi.fi> 26.11.27-1.fmi
- Add cancelation check in possibly long operations

* Sat Nov 21 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.21-1.fmi
- Desliver no longer leaves an open polyline with a single vertex, which is an invalid
  linestring and made isoline validation throw

* Fri Nov 20 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.20-1.fmi
- A closed last isoband ending at zero (for example -5...0 with closed_range) now includes zero;
  Range::adjust() skipped zero limits

* Fri Nov 13 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.13-1.fmi
- Include cleanup: headers include what they use and prefer forward declarations,
  unnecessary includes removed. No functional changes, but code using these headers may
  need to add includes it used to get indirectly

* Thu Nov 5 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.5-1.fmi
- Trax::smooth clamps the smoothing radius and pass count to sane limits

* Fri Oct 23 2026 Andris Pavēnis <andris.pavenis@fmi.fi> 26.10.23-1.fmi
- Bump version

* Sat Oct 17 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.17-1.fmi
- SmoothOptions.h: document the Pyramid method as not implemented and x-periodicity as coming from xperiod()
- Split functions with a cognitive complexity above 25 into smaller helpers, no functional changes

* Fri Oct 16 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.16-1.fmi
- Fixed compiler warnings and clang-tidy findings (unused code, unreachable code, empty statements, member initialization, parameter passing, noexcept), no functional changes

* Thu Oct 15 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.15-1.fmi
- Fixed mechanical clang-tidy findings (internal linkage, unused parameters, initialization, redundant code), no functional changes
- Fixed clang-tidy correctness findings (member initialization, rule of five, printf formats, dead stores)

* Sat Oct 03 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.3-1.fmi
- Treat infinite grid values as missing

* Fri Jun 26 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> 26.6.26-2.fmi
- Thread naming: Use ThreadPool worker naming to label contour workers trax-1..N

* Fri Jun 26 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.6.26-1.fmi
- Name the band-parallel worker threads "Trax 1" ... "Trax N" so they are identifiable in top/htop/gdb

* Tue Jun 23 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.6.23-1.fmi
- Parallelize contouring over horizontal row-bands instead of contour levels, scaling with grid height (~11x on 24 cores) and parallelizing single-level products
- Added Contour::set_worker_threads to inject a process-wide worker pool; threads() now selects the per-request band count
- Contouring falls back to single-threaded when no worker pool has been enabled, so callers may set threads() before the pool is wired up

* Mon Jun 22 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.6.22-1.fmi
- Fixed cell subdivision to not self-intersect in saddle cells with an asymptote between the edge intersections

* Wed Apr 22 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.4.22-1.fmi
- Added optional cell subdivision by bilinear interpolation

* Mon Apr 13 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> 26.4.13-1.fmi
- Added optional multi-threaded contouring
- Speed optimizations

* Wed Feb  4 2026 Andris Pavēnis <andris.pavenis@fmi.fi> 26.2.4-1.fmi
- Update to proj-9.7, gdal-3.12, fmt-12

* Mon Sep 29 2025 Mika Heiskanen <mika.heiskanen@fmi.fi> - 25.9.29-1.fmi
- Small performance improvements
- Fixed compiler warnings

* Thu Jun 19 2025 Andris Pavēnis <andris.pavenis@fmi.fi> 25.6.19-1.fmi
- Add support for RHEL 10 and RockyLinux 10

* Fri Apr 11 2025 Mika Heiskanen <mika.heiskanen@fmi.fi> - 25.4.11-1.fmi
- Fixed robustness issues when grid cell saddle point values are exactly the isoband high limit

* Tue Feb 18 2025 Andris Pavēnis <andris.pavenis@fmi.fi> 25.2.18-1.fmi
- Update to gdal-3.10, geos-3.13 and proj-9.5

* Wed Aug  7 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.8.7-1.fmi
- Update to gdal-3.8, geos-3.12, proj-94 and fmt-11

* Fri Jul 12 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.7.12-1.fmi
- Replace many boost library types with C++ standard library ones

* Fri May 24 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> - 24.5.24-1.fmi
- Speed improvements

* Thu Aug 17 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.8.17-1.fmi
- Moved Savitzky-Golay smoothing to Contour-engine

* Thu Aug  3 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.8.3-1.fmi
- Improved handling of rounding errors (BRAINSTORM-2679)

* Fri Jul 28 2023 Andris Pavēnis <andris.pavenis@fmi.fi> 23.7.28-1.fmi
- Repackage due to bulk ABI changes in macgyver/newbase/spine

* Tue Jul 25 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.25-1.fmi
- Changed sliver removal to be off by default for backward compatibility

* Mon Jul 24 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.24-2.fmi
- Silenced compiler warnings

* Mon Jul 24 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.24-1.fmi
- Added sliver removal

* Fri Jul 14 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.14-1.fmi
- Improved error handling and reporting
- Silenced compiler warnings

* Mon Jul 10 2023 Andris Pavēnis <andris.pavenis@fmi.fi> 23.7.10-1.fmi
- Use postgresql 15, gdal 3.5, geos 3.11 and proj-9.0

* Fri Jun  9 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.6.9-1.fmi
- Enabled calculating the line between missing data and valid data

* Thu Dec 22 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.12.22-1.fmi
- Fixed several issues reported by CodeChecker

* Mon Dec 19 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.12.19-1.fmi
- Added a shell size setting to let midpoint interpolation know when not to extrapolate outside the grid

* Mon Nov 28 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.11.28-1.fmi
- Silenced compiler warnings

* Fri Nov 25 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.11.25-1.fmi
- Add a second ring building phase to make sure all vertices have been processed

* Tue Nov 22 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.11.22-2.fmi
- Added logarithmic interpolation suitable for contouring radar data

* Tue Nov 22 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.11.22-1.fmi
- Use double for coordinates and intersection calculations to fix WMS topology errors due to lack of precision

* Thu Nov 17 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.11.17-1.fmi
- Fixed polyline::end_angle error handling

* Wed Nov 16 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.11.16-1.fmi
- Fixed crash bug in isoband building

* Mon Oct  3 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.10.3-2.fmi
- Fixed bug in isoband calculation for cells with one missing value

* Mon Oct  3 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.10.3-1.fmi
- Fixed an eternal loop when encountering too small holes

* Thu Sep 29 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.9.29-1.fmi
- Fixed global wrapped data problems
- Enabled signed grid coordinates to fix missing value contouring problems

* Thu Aug  4 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.8.4-1.fmi
- Bug fix to one 2x2 cell isoband case

* Thu Jun 16 2022 Andris Pavēnis <andris.pavenis@fmi.fi> 22.6.16-1.fmi
- Add support of RHEL9, upgrade to libpqxx-7.7.0 (rhel8+) and fmt-8.1.1

* Tue Jun  7 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.6.7-1.fmi
- More informative error messages on invalid contour limit specs
- Fixed sorting of isoband limits with NaN values

* Thu Jun  2 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.6.2-1.fmi
- Added Grid::shift method to enable better world wrapped contouring

* Wed May 18 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.18-1.fmi
- Fixed code to use isfinite instead of isnormal

* Mon May 16 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.16-1.fmi
- Added WKB methods needed by the GRIB-server

* Thu May  5 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.5-1.fmi
- Fixed more double vs float rounding issues

* Tue May  3 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.3-1.fmi
- Fixed double -> float rounding issues

* Mon May  2 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.2-1.fmi
- Fixed tiled contour bbox calculations

* Thu Apr 28 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.4.28-1.fmi
- Fixes to contouring missing value isobands

* Wed Apr 27 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.4.27-1.fmi
- Added inversion of missing value isobands

* Tue Apr 26 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.4.26-1.fmi
- Second release candidate

* Fri Feb 11 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.2.11-1.fmi
- Added automatic sort of given isoline/isoband limits

* Thu Feb 10 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.2.10-1.fmi
- First release candidate
