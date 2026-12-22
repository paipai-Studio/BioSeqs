// cobra_io_web.mbt — Remote model repositories (COBRApy cobra.io.web.*)
// Official sources: src/cobra/io/web/{abstract_model_repository,
// bigg_models_repository, biomodels_repository, cobrapy_repository,
// load}.py (cobrapy devel branch).

// ================================================================
// AbstractModelRepository (official cobra.io.web.abstract_model_repository)
// ================================================================

///|
/// Remote model repository type — the MoonBit mapping of the official
/// `AbstractModelRepository` inheritance tree (MoonBit has no ABC/trait
/// inheritance; an enum discriminates the three official concrete classes:
/// `Cobrapy`, `BiGGModels`, `BioModels`).  MoonBit has no HTTP client, so
/// the official `get_sbml(model_id) -> bytes` downloads are mapped to
/// URL/path construction helpers plus an injected fetch callback (see
/// `cobra_web_fetch_model`/`cobra_web_load_model`).
pub(all) enum CobraWebRepository {
  /// Local package data (official `Cobrapy`, url "file://").
  CobrapyRepo
  /// BiGG Models (official `BiGGModels`, url
  /// "https://bigg.ucsd.edu/static/models/").
  BiGGRepo
  /// BioModels (official `BioModels`, url
  /// "https://www.biomodels.org/model/").
  BioModelsRepo
}

///|
/// Repository name — the official `name` attribute ("Cobrapy"/"BiGG
/// Models"/"BioModels").
pub fn cobra_web_repository_name(repo : CobraWebRepository) -> String {
  match repo {
    CobrapyRepo => "Cobrapy"
    BiGGRepo => "BiGG Models"
    BioModelsRepo => "BioModels"
  }
}

///|
/// Repository base URL — the official `url` property.
pub fn cobra_web_repository_url(repo : CobraWebRepository) -> String {
  match repo {
    CobrapyRepo => "file://"
    BiGGRepo => "https://bigg.ucsd.edu/static/models/"
    BioModelsRepo => "https://www.biomodels.org/model/"
  }
}

///|
/// The official `DEFAULT_REPOSITORIES` tuple order: Cobrapy (local package
/// data) first, then BiGG Models, then BioModels — `load_model` searches
/// the model_id in this order.
pub fn cobra_web_default_repositories() -> Array[CobraWebRepository] {
  [CobrapyRepo, BiGGRepo, BioModelsRepo]
}

///|
/// SBML document path for the static-file repositories — the official
/// `get_sbml` builds "{model_id}.xml.gz" (Cobrapy joins it on the
/// "file://" base via importlib.resources, BiGG streams
/// "{url}/{model_id}.xml.gz" with httpx).  Returns None for
/// BioModelsRepo, whose official get_sbml is a two-step API + download
/// flow (see `cobra_web_bio_files_path`/`cobra_web_bio_download_path`).
pub fn cobra_web_repository_sbml_path(
  repo : CobraWebRepository,
  model_id : String,
) -> String? {
  match repo {
    CobrapyRepo => Some("file://" + model_id + ".xml.gz")
    BiGGRepo =>
      Some("https://bigg.ucsd.edu/static/models/" + model_id + ".xml.gz")
    BioModelsRepo => None
  }
}

// ================================================================
// BioModels repository helpers (official biomodels_repository.py)
// ================================================================

///|
/// BioModels file-listing API path — the official first step:
/// `self._url.join(f"files/{model_id}")` fetched with Accept:
/// application/json.
pub fn cobra_web_bio_files_path(model_id : String) -> String {
  "https://www.biomodels.org/model/files/" + model_id
}

///|
/// BioModels download path — the official second step:
/// `self._url.join(f"download/{model_id}")` with params
/// {"filename": model.name} and follow_redirects.
pub fn cobra_web_bio_download_path(
  model_id : String,
  filename : String,
) -> String {
  "https://www.biomodels.org/model/download/" +
  model_id +
  "?filename=" +
  filename
}

///|
/// BioModels file description — the MoonBit mapping of the official
/// `BioModelsFile` pydantic model (name + fileSize aliased field).
pub(all) struct CobraBioModelsFile {
  name : String
  size : Int32
}

///|
/// Parse the BioModels files JSON response — the official
/// `BioModelsFilesResponse` pydantic model ({"main": [{"name": ...,
/// "fileSize": ...}]}).  Returns None on structural mismatch; an absent
/// "main" key maps to an empty list (the official default).
pub fn cobra_web_bio_files_parse(
  json : JsonValue,
) -> Array[CobraBioModelsFile]? {
  match json {
    JsonObj(map) => {
      let files : Array[CobraBioModelsFile] = []
      match map.get("main") {
        Some(JsonArr(items)) =>
          for item in items {
            match item {
              JsonObj(entry) => {
                let name = match entry.get("name") {
                  Some(JsonStr(s)) => s
                  _ => return None
                }
                let size = match entry.get("fileSize") {
                  Some(JsonNum(v)) => v.to_int()
                  _ => return None
                }
                files.push({ name, size, })
              }
              _ => return None
            }
          }
        Some(_) => return None
        None => ()
      }
      Some(files)
    }
    _ => None
  }
}

///|
/// Find the first SBML (.xml) file in a BioModels file listing — the
/// official `for model in files.main: if model.name.endswith("xml")` loop
/// with the else-branch RuntimeError mapped to None (models deposited as
/// COMBINE (OMEX) archives are not supported by the official
/// implementation either).
pub fn cobra_web_bio_find_sbml_file(
  files : Array[CobraBioModelsFile],
) -> CobraBioModelsFile? {
  for f in files {
    if f.name.has_suffix("xml") {
      return Some(f)
    }
  }
  None
}

// ================================================================
// load_model (official cobra.io.web.load.load_model / _fetch_model)
// ================================================================

///|
/// MoonBit mapping of the official `_fetch_model`: attempt each repository
/// in order and return the first successful fetch.  In the official code a
/// repository's `get_sbml` raises OSError (local Cobrapy miss) or
/// httpx.HTTPStatusError with 404 (remote miss), both of which continue to
/// the next repository, while other HTTP/request errors raise RuntimeError
/// immediately; running out of repositories raises the final RuntimeError.
/// MoonBit has no HTTP client, so the download is injected via the `fetch`
/// callback (`Some(gzip SBML text)` on success, `None` on miss); this
/// function's None maps the official final RuntimeError ("The model '...'
/// could not be found in any of the repositories.").
pub fn cobra_web_fetch_model(
  model_id : String,
  repositories~ : Array[CobraWebRepository] = cobra_web_default_repositories(),
  fetch~ : (CobraWebRepository, String) -> String?,
) -> String? {
  for repo in repositories {
    match fetch(repo, model_id) {
      Some(data) => return Some(data)
      None => continue
    }
  }
  None
}

///|
/// MoonBit mapping of the official `cobra.io.load_model`: fetch the
/// gzip-compressed SBML document through `_fetch_model` and parse it into
/// a model.  The official `get_model_from_gzip_sbml` decompresses the
/// stream and parses with libsbml — MoonBit maps this to `gzip_decompress`
/// + `cobra_read_sbml` (the existing FbaModel SBML parser).  The official
/// `cache` parameter is documented as a disk cache but is a no-op in the
/// current release implementation (honestly kept as a recorded parameter).
/// The fetch callback contract: `Some(gzip-compressed SBML text bytes)` on
/// success (all three official repositories return gzip documents —
/// BiGG/Cobrapy natively as .xml.gz, BioModels compresses after download),
/// None on miss.  Returns None when no repository carries the model, the
/// document is not valid gzip, or the SBML does not parse.
pub fn cobra_web_load_model(
  model_id : String,
  repositories~ : Array[CobraWebRepository] = cobra_web_default_repositories(),
  cache~ : Bool = true,
  fetch~ : (CobraWebRepository, String) -> String?,
) -> FbaModel? {
  let _ = cache
  match cobra_web_fetch_model(model_id, repositories~, fetch~) {
    Some(data) => {
      let text = Some(gzip_decompress(data)) catch { _ => None }
      match text {
        Some(sbml) => cobra_read_sbml(sbml)
        None => None
      }
    }
    None => None
  }
}
