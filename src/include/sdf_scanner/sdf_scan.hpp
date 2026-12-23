#pragma once
#include "GraphMol/FileParsers/MolSupplier.h"
#include "duckdb/common/multi_file/multi_file_reader.hpp"
#include "duckdb/common/unique_ptr.hpp"
#include "duckdb/execution/execution_context.hpp"
#include "duckdb/function/function.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"

namespace duckdb {

//! The code here is based off the duckdb JSON extension

struct SDFScanData : public TableFunctionData {
public:
  SDFScanData();

  void Bind(ClientContext &context, TableFunctionBindInput &input);

  vector<OpenFileInfo> files;
  vector<string> column_names;
  vector<string> column_types;
};

struct SDFScanGlobalState {
public:
  SDFScanGlobalState(ClientContext &context, const SDFScanData &bind_data);

public:
  const SDFScanData &bind_data;
  unique_ptr<RDKit::v2::FileParsers::SDMolSupplier> mol_supplier;
  unique_ptr<RDKit::v2::FileParsers::SDMolSupplier> unsanitized_mol_supplier;
  //! the number of records in the SDF file
  idx_t length;
  //! The record number of the last record we have scanned in the SDF file
  idx_t offset;
  vector<string> column_names;
};

struct SDFScanLocalState {
public:
  SDFScanLocalState(ClientContext &context, SDFScanGlobalState &gstate);

public:
  //! Retrieves the next chunk of SDF records from the global state
  //! and populates the local state with its properties.
  void ExtractNextChunk(SDFScanGlobalState &gstate, SDFScanLocalState &lstate,
                        SDFScanData &bind_data);

public:
  //! scan_count signals to duckdb if scanning is complete.
  //! If nothing gets scanned in this chunk, the scan_count will remain zero
  //! and this indicates to the query engine that scanning is complete
  idx_t scan_count;
  vector<vector<string>> rows;

private:
  const SDFScanData &bind_data;
};

struct SDFGlobalTableFunctionState : public GlobalTableFunctionState {
public:
  SDFGlobalTableFunctionState(ClientContext &context,
                              TableFunctionInitInput &input);
  static unique_ptr<GlobalTableFunctionState>
  Init(ClientContext &context, TableFunctionInitInput &input);

public:
  SDFScanGlobalState state;
};

struct SDFLocalTableFunctionState : public LocalTableFunctionState {
public:
  SDFLocalTableFunctionState(ClientContext &context,
                             SDFScanGlobalState &gstate);
  static unique_ptr<LocalTableFunctionState>
  Init(ExecutionContext &context, TableFunctionInitInput &input,
       GlobalTableFunctionState *global_state);

public:
  SDFScanLocalState state;
};

struct SDFScan {
public:
  //! Scans the first record of the SDF and assumes that the properties in the
  //! first are the same for all records. This may be a poor assumption.
  static void AutoDetect(ClientContext &context, SDFScanData &bind_data,
                         vector<LogicalType> &return_types,
                         vector<string> &names);
  static double ScanProgress(ClientContext &context,
                             const FunctionData *bind_data_p,
                             const GlobalTableFunctionState *global_state);
};

} // namespace duckdb
