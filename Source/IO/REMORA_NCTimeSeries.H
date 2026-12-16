#ifndef _REMORA_NCTIMESEIRES_H_
#define _REMORA_NCTIMESEIRES_H_

#ifdef REMORA_USE_NETCDF

#include <string>
#include <memory>

#include <AMReX_AmrCore.H>

#include "REMORA_LatLonRegrid.H"
#include "REMORA_NCInterface.H"

/** \brief A class to hold and interpolate time series data read from a NetCDF file
 *
 * The class only ever holds the two time steps necessary to interpoplate to the current
 * simulation time.
 */
class NCTimeSeries
{
    public:
        /** \brief Constructor */
        NCTimeSeries (const amrex::Vector<std::string>& a_file_names,
                      const std::string a_field_name,
                      const std::string a_time_name,
                      const amrex::Box& a_domain,
                      amrex::MultiFab* a_mf_var,
                      bool a_is2d, bool a_save_interpolated,
                      double a_time_ref,
                      const amrex::Vector<std::unique_ptr<amrex::MultiFab>>* a_mskr,
                      const LatLonRegridOptions* a_regrid_options = nullptr,
                      const amrex::MultiFab* a_target_lon = nullptr,
                      const amrex::MultiFab* a_target_lat = nullptr);

        /** \brief Whether the field is interpolated from a lat-lon grid rather than read
         *         on the model grid */
        bool regridded () const { return regrid != nullptr; }

        /** \brief Whether every file stores the field as one value per time */
        bool spatially_uniform () const;

        /** \brief Where a series' files store a field */
        enum class SourceGridKind {
            model,    ///< on the model grid at the given index type (some files may be uniform)
            uniform,  ///< one value per time in every file
            latlon    ///< on a lat-lon grid in at least one file
        };

        /** \brief Classify the files of a series, by the rule Initialize applies to each.
         *         A variable that is missing counts as on the model grid, so that Initialize
         *         reports it. Collective. */
        static SourceGridKind source_grid (const amrex::Vector<std::string>& file_names,
                                           const std::string& field_name, const amrex::Box& domain,
                                           amrex::IndexType ixtype, bool is2d);

        /** \brief Read in time array from file and allocate data arrays */
        void Initialize ();

        /** \brief Calculate interpolated values at time, in seconds on the model clock,
         *         and fill data for level lev
         *
         * Without save_interpolated the data go into mf_lev on every call, also for a
         * repeated time, so the caller may change mf_lev in between.
         *
         * On a level above 0 the ghost cells of mf_lev that other boxes' valid cells cover are
         * then filled from them, unless caller_fills_ghosts: a caller that fills mf_lev's ghost
         * cells itself, right after, from mf_lev's valid cells, can skip that exchange. With
         * save_interpolated the saved buffer is filled instead of mf_lev, and its ghost cells
         * are always exchanged; the flag then has no effect. */
        void update_interpolated_to_time (double time, int lev,
                                          amrex::MultiFab* mf_lev,
                                          const amrex::Vector<amrex::Geometry>& geom,
                                          const amrex::Vector<amrex::IntVect>& ref_ratio,
                                          bool caller_fills_ghosts = false);

        /** \brief Access interpolated data saved for a specific level */
        const amrex::MultiFab* get_interpolated_mf (int lev) const;

        // Kernels. Public because CUDA does not allow a device lambda in a private member.

        /** \brief Interpolate in time, to l_time, between the records before and after that
         *         select_records chose, into dst: where the file holds data on level 0, or
         *         everywhere */
        void interpolate_records_in_time (amrex::MultiFab& dst, const amrex::MultiFab& before,
                                          const amrex::MultiFab& after, double l_time,
                                          bool data_box_only);

        /** \brief Fill mf_to_fill_lev on level lev, above 0, interpolating in space from the
         *         level-0 records interpolated in time to l_time */
        void fill_finer_level (int lev, amrex::MultiFab& mf_to_fill_lev,
                               const amrex::Vector<amrex::Geometry>& geom,
                               const amrex::Vector<amrex::IntVect>& ref_ratio, double l_time,
                               bool exchange_ghosts);

        /** \brief Copy a level-0 record, with its ghost cells extended beyond the domain,
         *         onto the coarse boxes under a finer level */
        void copy_extended_record (const amrex::MultiFab& record, amrex::MultiFab& patch,
                                   const amrex::Geometry& geom0, const amrex::IntVect& send_ghost);
    private:
        /** \brief Make mf_before and mf_after the records around l_time, the time within the
         *         series, reading them as needed. time, as given, is for messages. */
        void select_records (double time, double l_time);

        /** \brief Read in data from file at time index itime and fill into mf */
        void read_in_at_time (amrex::MultiFab* mf, int itime);

        /** \brief Everywhere the file holds data on level 0: the domain plus the ROMS ring
         *         outside a non-nodal edge */
        amrex::Box lev0_data_box () const;

        /** \brief Build cumulative refinement ratio from level 0 to lev */
        amrex::IntVect cumulative_ref_ratio (int lev,
                                             const amrex::Vector<amrex::IntVect>& ref_ratio) const;

        /// File names to read from
        amrex::Vector<std::string> file_names;
        /// Whether each file stores this field as one value per time record
        amrex::Vector<int> file_is_spatially_uniform;
        /// Whether each file stores this field on a lat-lon grid, to be interpolated
        amrex::Vector<int> file_is_regridded;

        /** How a field on another grid is interpolated (remora.frc_*), or null when this
         *  series is never interpolated from another grid */
        const LatLonRegridOptions* regrid_options = nullptr;
        /// Level 0 rho-point longitude and latitude, the interpolation targets
        const amrex::MultiFab* target_lon = nullptr;
        const amrex::MultiFab* target_lat = nullptr;
        /// Interpolation from the files' lat-lon grid, when they are on one
        std::unique_ptr<LatLonRegrid> regrid;
        /// Field name in netcdf file
        std::string field_name;
        /// Field name for time series in netcdf file
        std::string time_name;
        /// Domain
        amrex::Box domain;

        /// Whether the field we're reading in is 2d
        bool is2d;
        /** Whether to save interpolated results in mf_interpolated. If false,
         * data will be calculated to mf_var */
        bool save_interpolated;
        /** remora.time_ref: the reference date the model clock counts from. The
         * file's times are placed on that clock from the reference date in their
         * units attribute. Double, like every reference date. */
        double time_ref;

        /// Time points in netcdf file, in seconds on the model clock. Double, like
        /// every time on the model clock: see REMORA::t_new.
        amrex::Vector<double> ocean_times;
        /// File index to access a particular time
        amrex::Vector<int> file_for_time;
        /// Offset to access a particular time within its file
        amrex::Vector<int> file_itime_offset;
        /// Time index immediately before the last time interpolated to
        int i_time_before;
        /// Time in ocean_times immediately before the last time interpolated to
        double time_before;
        /// Time in ocean_times immediately after the last time interpolated to
        double time_after;
        /// Whether the time series is a cycle
        bool is_cycle;
        /// If a cycle, what is the cycle length?
        double cycle_length;

        /// Multifab to store data at time_before
        amrex::MultiFab* mf_before;
        /// Multifab to store data at time_after
        amrex::MultiFab* mf_after;
        /** The level-0 records under a finer level's boxes, with the ghost cells its spatial
         *  interpolation reads, as amrex::InterpFromCoarseLevel would gather them */
        struct FinerLevelPatch {
            /// The finer level's layout and cumulative refinement ratio these were made for
            amrex::BoxArray ba;
            amrex::DistributionMapping dm;
            amrex::IntVect ngrow;
            amrex::IntVect ratio;
            /// The level-0 ghost cells the copy reads
            amrex::IntVect send_ghost;
            /// Copies of the records, and their time interpolation, on the level's coarsened boxes
            amrex::MultiFab before;
            amrex::MultiFab after;
            amrex::MultiFab interp;
            /// Time indices of the records copied into before and after
            int i_before = -1;
            int i_after = -1;
        };
        /// For each level above 0 that has been filled
        amrex::Vector<std::unique_ptr<FinerLevelPatch>> finer_patch;
        /// Interpolated data on each requested AMR level if save_interpolated=true
        amrex::Vector<std::unique_ptr<amrex::MultiFab>> mf_interpolated_lev;
        /// Whether mf_interpolated_lev[lev] holds data at interpolated_time_lev[lev]
        amrex::Vector<int> have_interpolated_lev;
        /// Time, within the series, mf_interpolated_lev[lev] was last filled for
        amrex::Vector<double> interpolated_time_lev;

        /** Level of the most recent update. One series serves every level, and under
         * subcycling the levels ask for different times, so a saved buffer is only current
         * for the level that last updated it. Callers update immediately before reading;
         * this records enough to catch a caller that stops doing so. */
        int last_updated_lev = -1;
        /** Pointer to REMORA data that corresponds to the variable being interpolated.
         * Filled by update_interpolated_to_time if save_interpolated==false. Otherwise,
         * just used for getting box array, nodality, and distribution mapping */
        amrex::MultiFab* mf_var;
        /** REMORA::vec_mskr, whose element 0 is the level-0 rho-point mask; read when a
         *  record is, since the level may have been remade and the vector resized since the
         *  series was built */
        const amrex::Vector<std::unique_ptr<amrex::MultiFab>>* mskr = nullptr;
        /// Whether the number of land points holding missing values has been printed
        bool reported_missing = false;

        /// The boxes read_in_at_time reads on this rank, for the layout below
        amrex::Vector<amrex::Box> read_region;
        amrex::BoxArray read_region_ba;
        amrex::DistributionMapping read_region_dm;
        /** The file read_in_at_time read last, kept open for the records after it:
         * a parallel NetCDF-4 open costs about a second on a thousand ranks. Closed,
         * collectively, when the series moves on to another file or is destroyed. */
        std::unique_ptr<ncutils::NCFile> open_file;
        int open_file_index = -1;
};

#endif // REMORA_USE_NETCDF
#endif //_REMORA_NCTIMESEIRES_H_
