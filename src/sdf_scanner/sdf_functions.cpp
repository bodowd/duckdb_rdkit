#include "sdf_scanner/sdf_functions.hpp"
#include "duckdb/common/assert.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/common/multi_file/multi_file_reader.hpp"
#include "duckdb/common/named_parameter_map.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/types/vector.hpp"
#include "duckdb/function/function.hpp"
#include "duckdb/function/replacement_scan.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/parser/expression/constant_expression.hpp"
#include "duckdb/parser/expression/function_expression.hpp"
#include "duckdb/parser/tableref/table_function_ref.hpp"
#include "sdf_scanner/sdf_scan.hpp"
#include "types.hpp"
#include <unordered_map>

namespace duckdb {

const named_parameter_type_map_t REQUIRED_PARAMS = {
    {"columns", LogicalTypeId::STRUCT}};

static void ReadSDFFunction(ClientContext &context, TableFunctionInput &data_p,
                            DataChunk &output) {

  auto &gstate = data_p.global_state->Cast<SDFGlobalTableFunctionState>().state;
  auto &lstate = data_p.local_state->Cast<SDFLocalTableFunctionState>().state;
  auto bind_data = data_p.bind_data->Cast<SDFScanData>();

  lstate.ExtractNextChunk(gstate, lstate, bind_data);

  D_ASSERT(lstate.scan_count == lstate.rows.size());
  //! Set to the number of rows scanned
  //! If the cardinality is zero, it will signal to duckdb to not run the read
  //! function anymore because the scan is done.
  //! This is not equal to the number of rows returned.
  output.SetCardinality(lstate.scan_count);

  for (idx_t i = 0; i < lstate.rows.size(); i++) {
    for (idx_t j = 0; j < bind_data.column_names.size(); j++) {
      auto val = lstate.rows[i][j];
      //! handle the molecule column differently because it's a BLOB with
      //! potentially invalid UTF8
      if (bind_data.column_types.get(j) == Mol().ToString()) {
        //! Convert the reference to the DataChunk vector (mol_col) to a
        //! FlatVector with the string_t type so that we can add blobs to it.
        //! The molecule column may have invalid UTF8.
        auto &mol_col = output.data[j];
        auto col_data = FlatVector::GetData<string_t>(mol_col);
        col_data[i] = StringVector::AddStringOrBlob(mol_col, string_t(val));
      } else {
        if (val == "") {
          output.SetValue(j, i, Value(nullptr));
        } else {
          output.SetValue(j, i, Value(val));
        }
      }
    }
  }
}

unique_ptr<FunctionData> ReadSDFBind(ClientContext &context,
                                     TableFunctionBindInput &input,
                                     vector<LogicalType> &return_types,
                                     vector<string> &names) {
  auto bind_data = make_uniq<SDFScanData>();
  bind_data->Bind(context, input);
  if (input.table_function.name == "read_sdf_auto") {
    SDFScan::AutoDetect(context, *bind_data, return_types, names);
  } else {
    for (const auto &entry : REQUIRED_PARAMS) {
      auto key = entry.first;
      if (input.named_parameters.find(key) == input.named_parameters.end()) {
        throw BinderException("read_sdf requires the parameter \"%s\"", key);
      };
    }

    for (auto &entry : input.named_parameters) {
      auto parameter_name = StringUtil::Lower(entry.first);
      auto value = entry.second;
      if (value.IsNull()) {
        throw BinderException("read_sdf parameter \"%s\" cannot be NULL.",
                              parameter_name);
      }
      if (parameter_name == "columns") {
        auto &param_type = value.type();
        if (param_type.id() != LogicalTypeId::STRUCT) {
          throw BinderException(
              "read_sdf \"columns\" parameter requires a struct as input.");
        }
        auto &columns = StructValue::GetChildren(value);
        vector<string> types;
        D_ASSERT(StructType::GetChildCount(param_type) == columns.size());
        for (idx_t i = 0; i < columns.size(); i++) {
          auto &column_name = StructType::GetChildName(param_type, i);
          auto &column_type = columns[i];
          if (column_type.type().id() != LogicalTypeId::VARCHAR) {
            throw BinderException(
                "read_sdf \"columns\" parameter field must "
                "be a string (e.g. 'int' or 'varchar'), got %s: %s",
                column_name, column_type.ToString());
          }
          if (StringUtil::CIEquals(column_type.ToString(), Mol().ToString())) {
            names.push_back(Mol().ToString());
            types.push_back(Mol().ToString());
            return_types.emplace_back(Mol());
          } else {
            names.push_back(column_name);
            types.push_back(column_type.ToString());
            //! All columns that are not Mol type should be converted to a
            //! normal duckdb LogicalType
            return_types.emplace_back(TransformStringToLogicalType(
                StringValue::Get(column_type), context));
          }
        }
        D_ASSERT(names.size() == return_types.size());
        if (names.empty()) {
          throw BinderException(
              "read_sdf \"columns\" parameter needs at least one column.");
        }
        bind_data->column_names = names;
        bind_data->column_types = types;
      }
    }
  }

  if (bind_data->files.size() > 1) {
    throw NotImplementedException(
        "Reading more than one sdf file is currently not supported.");
  }

  return std::move(bind_data);
}

unique_ptr<TableRef>
SDFFunctions::ReadSDFReplacement(ClientContext &context,
                                 ReplacementScanInput &input,
                                 optional_ptr<ReplacementScanData> data) {
  auto table_name = ReplacementScan::GetFullPath(input);

  if (!ReplacementScan::CanReplace(table_name, {"sdf"})) {
    return nullptr;
  }

  auto table_function = make_uniq<TableFunctionRef>();
  vector<unique_ptr<ParsedExpression>> children;
  children.push_back(make_uniq<ConstantExpression>(Value(table_name)));
  table_function->function =
      make_uniq<FunctionExpression>("read_sdf_auto", std::move(children));

  return std::move(table_function);
}

vector<TableFunctionSet> SDFFunctions::GetTableFunctions() {
  vector<TableFunctionSet> functions;

  functions.push_back(GetReadSDFTableFunction());
  functions.push_back(GetReadSDFAutoTableFunction());

  return functions;
}

TableFunctionSet SDFFunctions::GetReadSDFTableFunction() {
  TableFunction table_function({LogicalType::VARCHAR}, ReadSDFFunction,
                               ReadSDFBind, SDFGlobalTableFunctionState::Init,
                               SDFLocalTableFunctionState::Init);
  table_function.name = "read_sdf";
  table_function.named_parameters["columns"] = LogicalType::ANY;
  table_function.table_scan_progress = SDFScan::ScanProgress;
  table_function.projection_pushdown = false;
  return MultiFileReader::CreateFunctionSet(table_function);
}

TableFunctionSet SDFFunctions::GetReadSDFAutoTableFunction() {
  TableFunction table_function({LogicalType::VARCHAR}, ReadSDFFunction,
                               ReadSDFBind, SDFGlobalTableFunctionState::Init,
                               SDFLocalTableFunctionState::Init);
  table_function.name = "read_sdf_auto";
  table_function.named_parameters["columns"] = LogicalType::ANY;
  table_function.table_scan_progress = SDFScan::ScanProgress;
  table_function.projection_pushdown = false;
  return MultiFileReader::CreateFunctionSet(table_function);
}

} // namespace duckdb
