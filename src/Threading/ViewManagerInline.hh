//------------------------------------------------------------------------------
// ViewManager
//
// Manage the movement for a collection of View objects between different
// memory spaces (GPU->CPU, CPU->GPU, etc)
//------------------------------------------------------------------------------

namespace Spheral {

//------------------------------------------------------------------------------
// Construct with a StateBase
//------------------------------------------------------------------------------
template<typename Dimension>
inline
ViewManager<Dimension>::ViewManager(const StateBase<Dimension>& state):
  mViewPtrs(),
  mStateBasePtr(&state) {
}

//------------------------------------------------------------------------------
// Enroll a View
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename ViewType>
inline
void
ViewManager<Dimension>::enroll(ViewType& view) {
  mViewPtrs.emplace_back(std::make_unique<ManagedView<ViewType>>(view));
}

//------------------------------------------------------------------------------
// Get a FieldView from the StateBase
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename Value>
inline
FieldView<Dimension, Value> 
ViewManager<Dimension>::field(const KeyType& key) {
  REQUIRE2(mStateBasePtr != nullptr,
           "ViewManager ERROR: attempt to extract field " << key << " from null State pointer");
  auto& f = mStateBasePtr->template field<Value>(key);
  auto fv = f.view();
  this->enroll(fv);
  return fv;
}

template<typename Dimension>
template<typename Value>
inline
FieldView<Dimension, Value> 
ViewManager<Dimension>::field(const KeyType& key,
                              const Value& dummy) {
  return this->template field<Value>(key);
}

//------------------------------------------------------------------------------
// Get a FieldListView from the StateBase
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename Value>
inline
FieldListView<Dimension, Value> 
ViewManager<Dimension>::fields(const KeyType& key,
                               bool allowNone) {
  REQUIRE2(mStateBasePtr != nullptr,
           "ViewManager ERROR: attempt to extract fields " << key << " from null State pointer");
  const auto fieldList = mStateBasePtr->template fields<Value>(key, allowNone);
  return this->fields(fieldList);
}

template<typename Dimension>
template<typename Value>
inline
FieldListView<Dimension, Value> 
ViewManager<Dimension>::fields(const KeyType& key,
                               const Value& dummy,
                               bool allowNone) {
  return this->template fields<Value>(key, allowNone);
}

//------------------------------------------------------------------------------
// Manage a persistent FieldList without copying its Fields, so writes through
// the view update the original FieldList.
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename Value>
inline
FieldListView<Dimension, Value>
ViewManager<Dimension>::refFields(FieldList<Dimension, Value>& fieldList) {
  auto result = fieldList.view();
  this->enroll(result);
  return result;
}

//------------------------------------------------------------------------------
// Manage a const or temporary FieldList, such as one of the DataBase FieldList
// accessors.  ManagedFieldList owns the outer FieldList metadata aliased by the
// returned FieldListView and forwards move/touch recursively.
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename Value>
inline
FieldListView<Dimension, Value>
ViewManager<Dimension>::fields(const FieldList<Dimension, Value>& fieldList) {
  auto managed = std::make_unique<ManagedFieldList<Dimension, Value>>(fieldList);
  auto result = managed->view();
  mViewPtrs.emplace_back(std::move(managed));
  return result;
}

//------------------------------------------------------------------------------
// Get an arbitrary type from the StateBase
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename Value, typename View>
inline
View
ViewManager<Dimension>::get(const KeyType& key) {
  REQUIRE2(mStateBasePtr != nullptr,
           "ViewManager ERROR: attempt to extract type for key " << key << " from null State pointer");
  auto& val = mStateBasePtr->template get<Value>(key);
  auto view = val.view();
  this->enroll(view);
  return view;
}

//------------------------------------------------------------------------------
// move all views
//------------------------------------------------------------------------------
template<typename Dimension>
inline
void
ViewManager<Dimension>::move(chai::ExecutionSpace space) {
  for (auto& vptr: mViewPtrs) {
    vptr->move(space);
  }
}

//------------------------------------------------------------------------------
// touch all views
//------------------------------------------------------------------------------
template<typename Dimension>
inline
void
ViewManager<Dimension>::touch(chai::ExecutionSpace space) {
  for (auto& vptr: mViewPtrs) {
    vptr->touch(space);
  }
}

//------------------------------------------------------------------------------
// Discard current values before a complete overwrite.
//------------------------------------------------------------------------------
template<typename Dimension>
inline
void
ViewManager<Dimension>::discard() {
  for (auto& vptr: mViewPtrs) {
    vptr->discard();
  }
}

//------------------------------------------------------------------------------
// Free storage owned by managed views which support explicit deallocation.
//------------------------------------------------------------------------------
template<typename Dimension>
inline
void
ViewManager<Dimension>::free() {
  for (auto& vptr: mViewPtrs) {
    vptr->free();
  }
}

}
