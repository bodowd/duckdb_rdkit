#include "sdf_scanner/sdf_scan.hpp"
#include "duckdb/common/allocator.hpp"
#include "duckdb/common/helper.hpp"
#include "duckdb/common/multi_file/multi_file_reader.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/unique_ptr.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "types.hpp"
#include "umbra_mol.hpp"
#include <memory>

namespace duckdb {
SDFScanData::SDFScanData() {}

void SDFScanData::Bind(ClientContext &context, TableFunctionBindInput &input) {
  auto multi_file_reader = MultiFileReader::Create(input.table_function);
  auto file_list = multi_file_reader->CreateFileList(context, input.inputs[0]);

  files = file_list->GetAllFiles();
}

unique_ptr<LocalTableFunctionState>
SDFLocalTableFunctionState::Init(ExecutionContext &context,
                                 TableFunctionInitInput &,
                                 GlobalTableFunctionState *global_state) {
  auto &gstate = global_state->Cast<SDFGlobalTableFunctionState>();
  auto result =
      make_uniq<SDFLocalTableFunctionState>(context.client, gstate.state);
  return std::move(result);
}

unique_ptr<GlobalTableFunctionState>
SDFGlobalTableFunctionState::Init(ClientContext &context,
                                  TableFunctionInitInput &input) {
  auto &bind_data = input.bind_data->Cast<SDFScanData>();
  auto result = make_uniq<SDFGlobalTableFunctionState>(context, input);
  auto &gstate = result->state;

  return std::move(result);
}

SDFScanGlobalState::SDFScanGlobalState(ClientContext &context_p,
                                       const SDFScanData &bind_data_p)
    : bind_data(bind_data_p) {
  RDKit::v2::FileParsers::MolFileParserParams params;
  params.sanitize = true;
  mol_supplier = make_uniq<RDKit::v2::FileParsers::SDMolSupplier>(
      bind_data.files[0].path, params);

  //! If a molblock is invalid, SDMolSupplier returns null for the entire
  //! record and we are unable to access the properties of that record.
  //! For now, we use a second SDMolSupplier with sanitization false
  //! in order to continue accessing the properties of a record with
  //! an invalid molblock
  RDKit::v2::FileParsers::MolFileParserParams unsanitized_params;
  unsanitized_params.sanitize = false;
  unsanitized_params.removeHs = false;
  unsanitized_params.strictParsing = false;
  unsanitized_mol_supplier = make_uniq<RDKit::v2::FileParsers::SDMolSupplier>(
      bind_data.files[0].path, unsanitized_params);

  length = mol_supplier->length();
  offset = 0;
}

SDFScanLocalState::SDFScanLocalState(ClientContext &context_p,
                                     SDFScanGlobalState &gstate_p)
    : scan_count(0), bind_data(gstate_p.bind_data) {}

SDFGlobalTableFunctionState::SDFGlobalTableFunctionState(
    ClientContext &context, TableFunctionInitInput &input)
    : state(context, input.bind_data->Cast<SDFScanData>()) {}

void SDFScanLocalState::ExtractNextChunk(SDFScanGlobalState &gstate,
                                         SDFScanLocalState &lstate,
                                         SDFScanData &bind_data) {

  lstate.scan_count = 0;
  lstate.rows.clear();

  while (lstate.scan_count < STANDARD_VECTOR_SIZE &&
         !gstate.mol_supplier->atEnd()) {
    auto remaining = gstate.length - lstate.scan_count;
    if (remaining == 0) {
      break;
    }

    bool printed_warning = false;
    vector<string> cur_row;
    auto cur_mol = gstate.mol_supplier->next();
    if (!cur_mol) {
      gstate.unsanitized_mol_supplier->moveTo(gstate.offset);
      cur_mol = gstate.unsanitized_mol_supplier->next();
      if (!cur_mol) {
        if (!printed_warning) {
          std::cout << "Molecule could not be constructed at record #: "
                    << gstate.offset << std::endl;
          printed_warning = true;
        }
        cur_row.emplace_back("");
        continue;
      }
    }

    for (idx_t i = 0; i < bind_data.column_names.size(); i++) {
      if (bind_data.column_types[i] == Mol().ToString()) {
        auto res = get_umbra_mol_string(*cur_mol);
        cur_row.emplace_back(res);
      } else {
        std::string prop;
        cur_mol->getPropIfPresent(bind_data.column_names[i], prop);
        cur_row.emplace_back(prop);
      }
    }
    lstate.rows.emplace_back(cur_row);
    lstate.scan_count++;
    gstate.offset++;
  }
}

void SDFScan::AutoDetect(ClientContext &context, SDFScanData &bind_data,
                         vector<LogicalType> &return_types,
                         vector<string> &names) {
  //! open the sd file to scan the first record. We assume that the fields
  //! of the first record is the same as all the records in the file.
  //! This may be a poor assumption.
  auto mol_supplier =
      make_uniq<RDKit::v2::FileParsers::SDMolSupplier>(bind_data.files[0].path);
  while (!mol_supplier->atEnd()) {

    auto cur_mol = mol_supplier->next();
    std::set<string> seen;
    if (cur_mol) {
      for (auto p : cur_mol->getPropList()) {
        //! These are props seem to be added by RDKit...these are there
        //! even if the SDF doesn't contain these properties
        if (p != "__computedProps" && p != "_Name" && p != "_MolFileInfo" &&
            p != "_MolFileComments" && p != "_MolFileChiralFlag" &&
            p != "numArom" && p != "_StereochemDone") {
          names.push_back(p);
          bind_data.column_types.emplace_back(
              LogicalTypeIdToString(LogicalTypeId::VARCHAR));
          return_types.emplace_back(TransformStringToLogicalType(
              StringValue::Get("VARCHAR"), context));
        }
      }
      break;
    }
  }
  mol_supplier->close();

  //! The molecule block is not in the getPropList
  names.push_back("mol");
  bind_data.column_types.push_back("Mol");
  return_types.emplace_back(Mol());
  bind_data.column_names = names;
}

SDFLocalTableFunctionState::SDFLocalTableFunctionState(
    ClientContext &context_p, SDFScanGlobalState &gstate_p)
    : state(context_p, gstate_p) {}

double SDFScan::ScanProgress(ClientContext &, const FunctionData *,
                             const GlobalTableFunctionState *global_state) {
  auto &gstate = global_state->Cast<SDFGlobalTableFunctionState>().state;
  return 100.0 * (double)gstate.offset / (double)gstate.length;
}

} // namespace duckdb
