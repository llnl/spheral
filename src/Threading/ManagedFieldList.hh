//---------------------------------Spheral++----------------------------------//
// ManagedFieldList -- own a FieldList and manage the lifetime/movement of its
// FieldListView.
//----------------------------------------------------------------------------//
#ifndef __Spheral_ManagedFieldList__
#define __Spheral_ManagedFieldList__

#include "Threading/ManagedViewBase.hh"
#include "Field/FieldList.hh"

namespace Spheral {

template<typename Dimension, typename Value>
class ManagedFieldList final: public ManagedViewBase {
public:
  using FieldListType = FieldList<Dimension, Value>;
  using ViewType = FieldListView<Dimension, Value>;

  explicit ManagedFieldList(const FieldListType& fields):
    ManagedViewBase(),
    mOwner(fields),
    mView(mOwner.view()) {
  }

  ManagedFieldList(const ManagedFieldList&) = delete;
  ManagedFieldList(ManagedFieldList&&) = delete;
  ManagedFieldList& operator=(const ManagedFieldList&) = delete;
  ManagedFieldList& operator=(ManagedFieldList&&) = delete;
  ~ManagedFieldList() override = default;

  ViewType view() const { return mView; }

  void move(chai::ExecutionSpace space) override  { mView.move(space); }
  void touch(chai::ExecutionSpace space) override { mView.touch(space); }
  void discard() override                         { mView.discard(); }
  void free() override                            { }

private:
  // Declaration order is intentional: destruction releases mView before the
  // FieldList storage to which it refers.
  FieldListType mOwner;
  ViewType mView;
};

} // namespace Spheral

#endif
